run_contract <- identical(
    tolower(Sys.getenv("POLYSTEST_RUN_MISSBAYES_CONTRACT", "false")),
    "true"
)
if (!run_contract) {
    message(
        "MissBayes/JAGS contract skipped. Set ",
        "POLYSTEST_RUN_MISSBAYES_CONTRACT=true to run it."
    )
    quit(save = "no", status = 0L)
}

required <- c(
    "PolySTest", "missBayes", "rjags", "coda", "limma",
    "SummarizedExperiment", "S4Vectors"
)
missing_packages <- required[!vapply(
    required,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
)]
if (length(missing_packages) > 0L) {
    stop("Contract dependencies missing: ", paste(missing_packages, collapse = ", "))
}

requested_commit <- "cd283693a16336d49e49a4132acc05822f92b2d6"
installed_description <- utils::packageDescription("missBayes")
installed_commit <- installed_description$RemoteSha
if (is.null(installed_commit) || !identical(installed_commit, requested_commit)) {
    stop(
        "Installed missBayes commit is '", installed_commit,
        "'; expected '", requested_commit, "'."
    )
}

feature_count <- 20L
replicate_count <- 3L
feature_ids <- paste0("contract_feature_", seq_len(feature_count))
sample_names <- c("A_1", "B_1", "A_2", "B_2", "A_3", "B_3")
feature_baseline <- seq(18.1, 21.9, length.out = feature_count)
effects <- rep(c(-0.7, -0.35, 0, 0.35, 0.7), length.out = feature_count)
replicate_offsets <- c(-0.18, 0.03, 0.15)

values <- matrix(
    NA_real_,
    nrow = feature_count + 1L,
    ncol = length(sample_names),
    dimnames = list(c(feature_ids, "contract_all_missing"), sample_names)
)
for (i in seq_len(feature_count)) {
    values[i, c(1L, 3L, 5L)] <- feature_baseline[i] + replicate_offsets
    values[i, c(2L, 4L, 6L)] <-
        feature_baseline[i] + effects[i] + rev(replicate_offsets)
}
values[cbind(c(1L, 2L, 4L, 7L, 11L, 16L), c(1L, 3L, 5L, 2L, 4L, 6L))] <- NA

sample_data <- data.frame(
    Condition = rep(c("A", "B"), replicate_count),
    Replicate = rep(seq_len(replicate_count), each = 2L),
    row.names = sample_names
)
experiment <- SummarizedExperiment::SummarizedExperiment(
    assays = list(quant = values),
    colData = sample_data
)
S4Vectors::metadata(experiment) <- list(
    NumCond = 2L,
    NumReps = replicate_count
)

requested_seed <- 20260731L
contract_settings <- PolySTest:::missbayes_default_settings()
contract_settings$n.adapt <- 100L
contract_settings$burn.in <- 100L
contract_settings$n.iter <- 250L

prepared <- PolySTest:::prepare_missbayes_input(
    experiment_input = experiment,
    comparison_snapshot = list(reference = "A", target = "B"),
    paired = FALSE,
    rope_half_width = 0.2,
    alpha = 0.05,
    seed = requested_seed,
    settings = contract_settings
)

api_outputs <- list()
capturing_analysis <- function(...) {
    output <- missBayes::BayesMissingModel(...)
    api_outputs[[length(api_outputs) + 1L]] <<- output
    output
}

first <- PolySTest:::run_missbayes_model(prepared, capturing_analysis)
second <- PolySTest:::run_missbayes_model(prepared, capturing_analysis)

first_api_output <- api_outputs[[1L]]
comparison_name <- prepared$comparison_snapshot$name
if (!(comparison_name %in% names(first_api_output)) ||
    !is.data.frame(first_api_output[[comparison_name]])) {
    stop("Pinned MissBayes did not return the selected comparison as a table.")
}
observed_api_row_names <- rownames(first_api_output[[comparison_name]])
api_row_names_identical_to_submitted <- identical(
    observed_api_row_names,
    prepared$estimable_feature_ids
)
if (!api_row_names_identical_to_submitted) {
    stop(
        "Pinned MissBayes feature row-name behavior diverged. Observed: [",
        paste(observed_api_row_names, collapse = ", "),
        "]; submitted: [",
        paste(prepared$estimable_feature_ids, collapse = ", "), "]."
    )
}
api_row_name_behavior <- "preserved_submitted_feature_ids_in_order"

expected_raw_fields <- c(
    "HDI_Low", "HDI_High", "Median", "pLtCompVal", "pLtROPE",
    "pInROPE", "pGtROPE", "ESS", "MCSE", "max_rhat", "Convergence"
)
observed_raw_fields <- names(first$raw)
if (!identical(observed_raw_fields, expected_raw_fields)) {
    stop(
        "MissBayes raw fields diverged. Observed: ",
        paste(observed_raw_fields, collapse = ", ")
    )
}
if (!any(first$results$fit_status == "estimated")) {
    stop("The contract fit returned no estimable features.")
}
if (!identical(
    first$results$fit_status[first$results$feature_id == "contract_all_missing"],
    "not_estimable"
)) {
    stop("The all-missing feature was not reinserted as not_estimable.")
}
if (any(!is.na(
    first$results$decision[first$results$fit_status != "estimated"]
))) {
    stop("Non-estimated contract rows received a decision classification.")
}

expected_uncertain_count <- sum(
    first$results$fit_status == "estimated" &
        first$results$decision == "uncertain",
    na.rm = TRUE
)
expected_poor_convergence_count <- sum(
    first$results$fit_status == "estimated" &
        tolower(trimws(first$results$convergence)) == "poor",
    na.rm = TRUE
)
expected_moderate_convergence_count <- sum(
    first$results$fit_status == "estimated" &
        tolower(trimws(first$results$convergence)) == "moderate",
    na.rm = TRUE
)
if (!identical(first$summary$uncertain_count, expected_uncertain_count) ||
    !identical(
        first$summary$poor_convergence_count,
        expected_poor_convergence_count
    ) ||
    !identical(
        first$summary$moderate_convergence_count,
        expected_moderate_convergence_count
    )) {
    stop("Contract decision or convergence summary counts are inconsistent.")
}

identical_raw_repeat <- identical(first$raw, second$raw)
identical_normalized_repeat <- identical(first$results, second$results)
reproducibility_demonstrated <-
    identical_raw_repeat && identical_normalized_repeat

model_files <- c(
    truncated_normal = system.file("extdata", "model.txt", package = "missBayes"),
    logistic = system.file("extdata", "model_logit.txt", package = "missBayes")
)
if (any(!nzchar(model_files))) {
    stop("Installed MissBayes model files were not found through system.file().")
}
model_hashes <- unname(tools::md5sum(model_files))

probability_columns <- c(
    "probability_below_rope", "probability_within_rope",
    "probability_above_rope"
)
probability_values <- unlist(first$results[probability_columns], use.names = FALSE)
probability_values <- probability_values[is.finite(probability_values)]
raw_rope_values <- unlist(
    first$raw[c("pLtROPE", "pInROPE", "pGtROPE")],
    use.names = FALSE
)
raw_rope_values <- raw_rope_values[is.finite(raw_rope_values)]

output_lines <- c(
    "contract_status=PASS",
    paste0("requested_seed=", requested_seed),
    paste0("r_version=", R.version.string),
    paste0("polystest_version=", as.character(utils::packageVersion("PolySTest"))),
    paste0("missbayes_version=", as.character(utils::packageVersion("missBayes"))),
    paste0("missbayes_requested_commit=", requested_commit),
    paste0("missbayes_installed_commit=", installed_commit),
    paste0("rjags_version=", as.character(utils::packageVersion("rjags"))),
    paste0("jags_version=", as.character(rjags::jags.version())),
    paste0("coda_version=", as.character(utils::packageVersion("coda"))),
    paste0("limma_version=", as.character(utils::packageVersion("limma"))),
    paste0("model_truncated_normal_path=", model_files[["truncated_normal"]]),
    paste0("model_truncated_normal_md5=", model_hashes[[1L]]),
    paste0("model_logistic_path=", model_files[["logistic"]]),
    paste0("model_logistic_md5=", model_hashes[[2L]]),
    paste0("comparison=", prepared$comparison_snapshot$name),
    paste0("rope=", paste(prepared$rope, collapse = ",")),
    paste0("alpha=", prepared$alpha),
    paste0("threshold=", prepared$settings$threshold),
    paste0("parallel=", prepared$settings$parallel),
    paste0("n.adapt=", prepared$settings$n.adapt),
    paste0("burn.in=", prepared$settings$burn.in),
    paste0("n.iter=", prepared$settings$n.iter),
    paste0("n.chains=", prepared$settings$n.chains),
    paste0("mcmcDiag=", prepared$settings$mcmcDiag),
    paste0("submitted_feature_count=", nrow(prepared$values)),
    paste0("normalized_feature_count=", nrow(first$results)),
    paste0("raw_api_row_name_behavior=", api_row_name_behavior),
    paste0(
        "raw_api_row_names_identical_to_submitted=",
        api_row_names_identical_to_submitted
    ),
    paste0("raw_api_row_name_count=", length(observed_api_row_names)),
    paste0("not_estimable_count=", first$summary$not_estimable_count),
    paste0("fit_failed_count=", first$summary$fit_failed_count),
    paste0(
        "poor_convergence_count=",
        first$summary$poor_convergence_count
    ),
    paste0(
        "moderate_convergence_count=",
        first$summary$moderate_convergence_count
    ),
    paste0("raw_output_fields=", paste(observed_raw_fields, collapse = ",")),
    paste0("normalized_output_fields=", paste(names(first$results), collapse = ",")),
    "raw_rope_probability_scale=percent_0_to_100",
    paste0(
        "raw_rope_probability_observed_range=",
        paste(range(raw_rope_values), collapse = ",")
    ),
    "normalized_rope_probability_scale=probability_0_to_1",
    paste0(
        "normalized_rope_probability_observed_range=",
        paste(range(probability_values), collapse = ",")
    ),
    "pLtCompVal_scale=probability_0_to_0.5",
    paste0(
        "pLtCompVal_observed_range=",
        paste(range(first$raw$pLtCompVal, na.rm = TRUE), collapse = ",")
    ),
    paste0(
        "estimated_bayesian_directional_fdr=",
        first$summary$estimated_bayesian_directional_fdr
    ),
    paste0("repeat_raw_identical=", identical_raw_repeat),
    paste0("repeat_normalized_identical=", identical_normalized_repeat),
    paste0(
        "deterministic_reproducibility_demonstrated=",
        reproducibility_demonstrated
    ),
    paste0(
        "reproducibility_conclusion=",
        if (reproducibility_demonstrated) {
            "same requested seed produced identical raw and normalized outputs in this contract"
        } else {
            "same requested seed did not produce identical outputs; determinism is not claimed"
        }
    )
)

cat(paste(output_lines, collapse = "\n"), "\n", sep = "")
output_path <- Sys.getenv("POLYSTEST_CONTRACT_OUTPUT", "")
if (nzchar(output_path)) {
    dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
    writeLines(output_lines, output_path, useBytes = TRUE)
}

if (!reproducibility_demonstrated) {
    message(
        "Repeat-run contract passed structurally, but deterministic ",
        "reproducibility was not demonstrated."
    )
}
