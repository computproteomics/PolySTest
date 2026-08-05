run_contract <- identical(
    tolower(Sys.getenv(
        "POLYSTEST_RUN_MISSBAYES_PLOT_CONTRACT",
        "false"
    )),
    "true"
)
if (!run_contract) {
    message(
        "MissBayes posterior-refit contract skipped. Set ",
        "POLYSTEST_RUN_MISSBAYES_PLOT_CONTRACT=true to run it."
    )
    quit(save = "no", status = 0L)
}

required <- c(
    "PolySTest", "missBayes", "rjags", "mirai", "promises", "later",
    "shiny", "SummarizedExperiment", "S4Vectors"
)
missing_packages <- required[!vapply(
    required,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
)]
if (length(missing_packages) > 0L) {
    stop(
        "Posterior-refit contract dependencies missing: ",
        paste(missing_packages, collapse = ", ")
    )
}

feature_count <- 20L
replicate_count <- 3L
feature_ids <- paste0("plot_feature_", seq_len(feature_count))
sample_names <- c("A_1", "B_1", "A_2", "B_2", "A_3", "B_3")
baseline <- seq(18.1, 21.9, length.out = feature_count)
effects <- rep(c(-0.7, -0.35, 0, 0.35, 0.7), length.out = feature_count)
offsets <- c(-0.18, 0.03, 0.15)
values <- matrix(
    NA_real_,
    nrow = feature_count + 1L,
    ncol = length(sample_names),
    dimnames = list(c(feature_ids, "plot_all_missing"), sample_names)
)
for (index in seq_len(feature_count)) {
    values[index, c(1L, 3L, 5L)] <- baseline[index] + offsets
    values[index, c(2L, 4L, 6L)] <-
        baseline[index] + effects[index] + rev(offsets)
}
values[cbind(c(1L, 2L, 4L, 7L, 11L, 16L), c(1L, 3L, 5L, 2L, 4L, 6L))] <- NA

sample_data <- S4Vectors::DataFrame(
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

settings <- PolySTest:::missbayes_stage4_settings()
result <- list(
    status = "success",
    run_id = 1L,
    experiment_id = 1L,
    comparison = list(reference = "A", target = "B", name = "B_vs_A"),
    table = data.frame(
        feature_id = c(feature_ids, "plot_all_missing"),
        fit_status = c(rep("estimated", feature_count), "not_estimable"),
        stringsAsFactors = FALSE
    ),
    settings = settings,
    alpha = PolySTest:::missbayes_stage5_default_alpha(),
    metadata = list(
        rope = settings$ROPE,
        alpha = PolySTest:::missbayes_stage5_default_alpha(),
        requested_seed = PolySTest:::missbayes_stage4_seed()
    )
)
missbayes_state <- list(
    result = result,
    status = "success",
    error = NULL,
    run_id = 1L,
    experiment_id = 1L,
    snapshot = NULL,
    stale = FALSE
)
prepared <- PolySTest:::prepare_missbayes_plot_run(
    plot_state = PolySTest:::new_missbayes_plot_state(1L),
    missbayes_state = missbayes_state,
    experiment_input = experiment,
    selected_feature_id = "plot_feature_3",
    requested_seed = PolySTest:::missbayes_stage6_plot_seed()
)

runtime <- PolySTest:::configure_missbayes_runtime(workers = 1L)
host_pid <- Sys.getpid()
resolved <- NULL
rejected <- NULL
contract_server <- function(input, output, session) {
    task <- shiny::ExtendedTask$new(function(payload) {
        PolySTest:::submit_missbayes_plot_task(payload)
    })
    shiny::observe({
        task_status <- task$status()
        if (identical(task_status, "success")) {
            resolved <<- task$result()
        } else if (identical(task_status, "error")) {
            rejected <<- tryCatch(task$result(), error = identity)
        }
    })
    session$userData$missbayes_plot_task <- task
}
shiny::testServer(contract_server, {
    session$userData$missbayes_plot_task$invoke(prepared$payload)
    deadline <- Sys.time() + 600
    while (is.null(resolved) && is.null(rejected) && Sys.time() < deadline) {
        later::run_now(timeoutSecs = 0.1)
        session$flushReact()
    }
})
if (!is.null(rejected)) {
    stop("Posterior-refit promise rejected: ", conditionMessage(rejected))
}
if (is.null(resolved)) {
    stop("Posterior-refit contract timed out after 600 seconds.")
}
if (!identical(resolved$status, "success")) {
    stop("Posterior-refit worker returned error: ", resolved$error)
}
if (identical(resolved$runtime$worker_pid, host_pid)) {
    stop("Posterior refit executed in the host R process.")
}
if (!is.raw(resolved$plot_png) || length(resolved$plot_png) == 0L) {
    stop("Posterior-refit worker did not return non-empty PNG bytes.")
}
png_signature <- as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))
if (!identical(resolved$plot_png[seq_along(png_signature)], png_signature)) {
    stop("Posterior-refit worker payload is not a PNG.")
}
if (!identical(resolved$feature_id, "plot_feature_3") ||
    !identical(resolved$comparison$name, "B_vs_A") ||
    !identical(resolved$rope, settings$ROPE)) {
    stop("Posterior-refit metadata changed in transit.")
}
if (!isTRUE(resolved$runtime$temporary_file_removed) ||
    file.exists(resolved$runtime$temporary_file)) {
    stop("Posterior-refit worker temporary PNG was not removed.")
}
if (!isTRUE(resolved$metadata$fresh_refit) ||
    isTRUE(resolved$metadata$reuses_table_posterior_samples)) {
    stop("Posterior-refit semantics were not recorded correctly.")
}

cat(
    paste0(
        c(
            "posterior_plot_contract_status=PASS",
            paste0("host_pid=", host_pid),
            paste0("worker_pid=", resolved$runtime$worker_pid),
            paste0("workers=", runtime$workers),
            paste0("plot_run_id=", resolved$plot_run_id),
            paste0("experiment_id=", resolved$experiment_id),
            paste0("source_missbayes_run_id=", resolved$source_missbayes_run_id),
            paste0("feature_id=", resolved$feature_id),
            paste0("comparison=", resolved$comparison$name),
            paste0("rope=", paste(resolved$rope, collapse = ",")),
            paste0("seed=", resolved$seed),
            paste0("plot_bytes=", length(resolved$plot_png)),
            paste0("temporary_file=", resolved$runtime$temporary_file),
            paste0(
                "temporary_file_removed=",
                resolved$runtime$temporary_file_removed
            ),
            paste0("elapsed_seconds=", resolved$runtime$elapsed_seconds),
            paste0(
                "missbayes_source_revision=",
                resolved$metadata$missbayes_source_revision
            )
        ),
        collapse = "\n"
    ),
    "\n",
    sep = ""
)
