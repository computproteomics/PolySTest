# Internal adapter functions for the optional MissBayes workflow.
#
# These functions deliberately have no Shiny dependencies. They prepare an
# immutable snapshot, invoke the optional package through an injectable
# function, and normalize its output without changing PolySTest state.

missbayes_default_settings <- function() {
    list(
        filter4NAs = FALSE,
        threshold = 0,
        parallel = FALSE,
        n.adapt = 1000L,
        burn.in = 500L,
        n.iter = 10000L,
        n.chains = 2L,
        mcmcDiag = TRUE
    )
}

validate_missbayes_settings <- function(settings = missbayes_default_settings()) {
    defaults <- missbayes_default_settings()
    if (!is.list(settings) || is.null(names(settings))) {
        stop("MissBayes settings must be a named list.")
    }
    unknown <- setdiff(names(settings), names(defaults))
    if (length(unknown) > 0) {
        stop(
            "Unknown MissBayes settings: ",
            paste(unknown, collapse = ", "), "."
        )
    }
    settings <- utils::modifyList(defaults, settings)

    if (!identical(settings$filter4NAs, FALSE)) {
        stop("MissBayes filter4NAs must be FALSE for normalized row alignment.")
    }
    if (!identical(settings$threshold, 0) &&
        !identical(settings$threshold, 0L)) {
        stop("MissBayes threshold is fixed at 0 for the initial integration.")
    }
    if (!identical(settings$parallel, FALSE)) {
        stop("MissBayes internal parallel processing must be FALSE.")
    }
    if (!identical(settings$mcmcDiag, TRUE)) {
        stop("MissBayes MCMC diagnostics must be enabled.")
    }

    integer_fields <- c("n.adapt", "burn.in", "n.iter", "n.chains")
    for (field in integer_fields) {
        value <- settings[[field]]
        if (length(value) != 1L || is.na(value) || !is.finite(value) ||
            value <= 0 || value != as.integer(value)) {
            stop("MissBayes ", field, " must be a positive integer.")
        }
        settings[[field]] <- as.integer(value)
    }
    if (settings$n.chains != 2L) {
        stop("MissBayes n.chains is fixed at 2 for the initial integration.")
    }

    settings$threshold <- 0
    settings
}

validate_missbayes_comparison_snapshot <- function(snapshot,
                                                    available_conditions) {
    conditions <- as.character(available_conditions)
    if (length(conditions) < 2L || anyNA(conditions) ||
        any(!nzchar(conditions)) || anyDuplicated(conditions)) {
        stop("Available conditions must be unique, non-empty names.")
    }

    if (is.data.frame(snapshot) || is.matrix(snapshot)) {
        if (nrow(snapshot) != 1L || ncol(snapshot) != 2L) {
            stop("A MissBayes comparison snapshot must contain exactly one pair.")
        }
        if (!is.null(colnames(snapshot)) &&
            all(c("reference", "target") %in% colnames(snapshot))) {
            reference <- snapshot[1L, "reference"]
            target <- snapshot[1L, "target"]
        } else {
            reference <- snapshot[1L, 1L]
            target <- snapshot[1L, 2L]
        }
    } else if (is.list(snapshot) &&
               all(c("reference", "target") %in% names(snapshot))) {
        reference <- snapshot$reference
        target <- snapshot$target
    } else {
        stop(
            "A MissBayes comparison snapshot must supply reference and target."
        )
    }

    reference <- as.character(reference)
    target <- as.character(target)
    if (length(reference) != 1L || length(target) != 1L ||
        is.na(reference) || is.na(target) ||
        !nzchar(reference) || !nzchar(target)) {
        stop("MissBayes reference and target must be single, non-empty names.")
    }
    if (identical(reference, target)) {
        stop("MissBayes reference and target conditions must differ.")
    }
    missing_conditions <- setdiff(c(reference, target), conditions)
    if (length(missing_conditions) > 0L) {
        stop(
            "MissBayes comparison contains unknown conditions: ",
            paste(missing_conditions, collapse = ", "), "."
        )
    }

    list(
        reference = reference,
        target = target,
        name = paste0(target, "_vs_", reference)
    )
}

.validate_missbayes_probability_cutoff <- function(alpha) {
    if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) ||
        !is.finite(alpha) || alpha < 0 || alpha >= 0.5) {
        stop("MissBayes alpha must be a finite value in [0, 0.5).")
    }
    as.numeric(alpha)
}

.validate_missbayes_rope_half_width <- function(rope_half_width) {
    if (!is.numeric(rope_half_width) || length(rope_half_width) != 1L ||
        is.na(rope_half_width) || !is.finite(rope_half_width) ||
        rope_half_width < 0) {
        stop("MissBayes ROPE half-width must be a finite non-negative value.")
    }
    as.numeric(rope_half_width)
}

.validate_missbayes_seed <- function(seed) {
    if (is.null(seed)) {
        return(NULL)
    }
    if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
        !is.finite(seed) || seed < 0 || seed > .Machine$integer.max ||
        seed != as.integer(seed)) {
        stop("MissBayes seed must be NULL or a non-negative integer.")
    }
    as.integer(seed)
}

prepare_missbayes_input <- function(experiment_input,
                                    comparison_snapshot,
                                    paired,
                                    rope_half_width = 0.2,
                                    alpha = 0.05,
                                    seed = NULL,
                                    settings = missbayes_default_settings()) {
    if (isTRUE(paired)) {
        stop(
            "MissBayes does not support paired or blocked designs; ",
            "the run is blocked."
        )
    }
    if (!identical(paired, FALSE)) {
        stop("The paired-design flag must be explicitly TRUE or FALSE.")
    }
    if (!methods::is(experiment_input, "SummarizedExperiment")) {
        stop("experiment_input must be a SummarizedExperiment.")
    }

    alpha <- .validate_missbayes_probability_cutoff(alpha)
    rope_half_width <-
        .validate_missbayes_rope_half_width(rope_half_width)
    seed <- .validate_missbayes_seed(seed)
    settings <- validate_missbayes_settings(settings)

    assay_names <- SummarizedExperiment::assayNames(experiment_input)
    if (!("quant" %in% assay_names)) {
        stop("experiment_input must contain an assay named 'quant'.")
    }
    source_values <- SummarizedExperiment::assay(experiment_input, "quant")
    if (!is.matrix(source_values) || !is.numeric(source_values)) {
        stop("The MissBayes quant assay must be a numeric matrix.")
    }
    if (is.null(rownames(source_values)) ||
        anyNA(rownames(source_values)) ||
        any(!nzchar(rownames(source_values))) ||
        anyDuplicated(rownames(source_values))) {
        stop("MissBayes feature identifiers must be unique and non-empty.")
    }
    if (is.null(colnames(source_values)) ||
        anyNA(colnames(source_values)) ||
        any(!nzchar(colnames(source_values))) ||
        anyDuplicated(colnames(source_values))) {
        stop("MissBayes sample names must be unique and non-empty.")
    }

    sample_data <- as.data.frame(
        SummarizedExperiment::colData(experiment_input),
        stringsAsFactors = FALSE
    )
    if (!all(c("Condition", "Replicate") %in% names(sample_data))) {
        stop("Sample metadata must contain Condition and Replicate columns.")
    }
    if (nrow(sample_data) != ncol(source_values)) {
        stop("Sample metadata rows must match assay columns.")
    }
    if (!identical(rownames(sample_data), colnames(source_values))) {
        stop("Sample metadata row names must match assay sample names in order.")
    }

    experiment_metadata <- S4Vectors::metadata(experiment_input)
    if (!all(c("NumCond", "NumReps") %in% names(experiment_metadata))) {
        stop("Experiment metadata must contain NumCond and NumReps.")
    }
    num_conditions <- experiment_metadata$NumCond
    num_replicates <- experiment_metadata$NumReps
    for (entry in list(
        NumCond = num_conditions,
        NumReps = num_replicates
    )) {
        if (length(entry) != 1L || is.na(entry) || !is.finite(entry) ||
            entry <= 0 || entry != as.integer(entry)) {
            stop("NumCond and NumReps must be positive integers.")
        }
    }
    num_conditions <- as.integer(num_conditions)
    num_replicates <- as.integer(num_replicates)
    expected_samples <- num_conditions * num_replicates
    if (ncol(source_values) != expected_samples) {
        stop(
            "MissBayes expected ", expected_samples,
            " samples from NumCond * NumReps, but found ",
            ncol(source_values), "."
        )
    }

    condition <- as.character(sample_data$Condition)
    replicate <- sample_data$Replicate
    if (anyNA(condition) || any(!nzchar(condition)) || anyNA(replicate)) {
        stop("Condition and Replicate metadata must not be missing or empty.")
    }
    condition_levels <- unique(condition)
    if (length(condition_levels) != num_conditions) {
        stop(
            "Condition metadata contains ", length(condition_levels),
            " groups; NumCond declares ", num_conditions, "."
        )
    }
    group_counts <- table(factor(condition, levels = condition_levels))
    if (any(group_counts != num_replicates)) {
        stop(
            "MissBayes requires balanced groups with exactly NumReps samples ",
            "per condition."
        )
    }
    replicate_by_condition <- split(as.character(replicate), condition)
    if (any(vapply(
        replicate_by_condition,
        function(x) length(unique(x)) != num_replicates,
        logical(1)
    ))) {
        stop("Replicate identifiers must be unique within each condition.")
    }
    replicate_sets <- lapply(replicate_by_condition, function(x) sort(unique(x)))
    if (!all(vapply(
        replicate_sets,
        identical,
        logical(1),
        replicate_sets[[1L]]
    ))) {
        stop("Balanced conditions must share the same replicate identifiers.")
    }

    comparison <- validate_missbayes_comparison_snapshot(
        comparison_snapshot,
        condition_levels
    )

    # Construct a guaranteed copy before replacing non-finite values.
    values <- matrix(
        as.numeric(source_values),
        nrow = nrow(source_values),
        ncol = ncol(source_values),
        dimnames = dimnames(source_values)
    )
    values[!is.finite(values)] <- NA_real_

    all_missing <- rowSums(!is.na(values)) == 0L
    sample_order <- order(
        match(condition, condition_levels),
        replicate,
        seq_along(condition)
    )
    values <- values[!all_missing, sample_order, drop = FALSE]
    ordered_condition <- condition[sample_order]
    groups <- factor(ordered_condition, levels = condition_levels)

    contrast <- matrix(
        0,
        nrow = length(condition_levels),
        ncol = 1L,
        dimnames = list(condition_levels, comparison$name)
    )
    contrast[comparison$reference, 1L] <- -1
    contrast[comparison$target, 1L] <- 1

    prepared <- list(
        values = values,
        groups = groups,
        comparison = contrast,
        comparison_snapshot = comparison,
        feature_ids = rownames(source_values),
        estimable_feature_ids = rownames(source_values)[!all_missing],
        all_missing_feature_ids = rownames(source_values)[all_missing],
        all_missing = unname(all_missing),
        sample_order = unname(sample_order),
        sample_names = colnames(values),
        original_sample_names = colnames(source_values),
        original_condition = condition,
        ordered_condition = ordered_condition,
        rope_half_width = rope_half_width,
        rope = c(-rope_half_width, rope_half_width),
        alpha = alpha,
        seed = seed,
        settings = settings,
        num_conditions = num_conditions,
        num_replicates = num_replicates
    )
    class(prepared) <- c("polystest_missbayes_input", "list")
    prepared
}

.empty_missbayes_raw <- function(feature_ids) {
    output <- data.frame(
        HDI_Low = rep(NA_real_, length(feature_ids)),
        HDI_High = rep(NA_real_, length(feature_ids)),
        Median = rep(NA_real_, length(feature_ids)),
        pLtCompVal = rep(NA_real_, length(feature_ids)),
        pLtROPE = rep(NA_real_, length(feature_ids)),
        pInROPE = rep(NA_real_, length(feature_ids)),
        pGtROPE = rep(NA_real_, length(feature_ids)),
        ESS = rep(NA_real_, length(feature_ids)),
        MCSE = rep(NA_real_, length(feature_ids)),
        max_rhat = rep(NA_real_, length(feature_ids)),
        Convergence = rep(NA_character_, length(feature_ids)),
        stringsAsFactors = FALSE,
        row.names = feature_ids
    )
    output
}

.format_missbayes_feature_ids <- function(ids, limit = 10L) {
    ids <- as.character(ids)
    if (length(ids) == 0L) {
        return("<none>")
    }
    shown <- utils::head(ids, limit)
    suffix <- if (length(ids) > limit) {
        paste0(", ... (+", length(ids) - limit, " more)")
    } else {
        ""
    }
    paste0(paste(shown, collapse = ", "), suffix)
}

.stop_missbayes_feature_identity_mismatch <- function(expected_ids,
                                                       returned_ids,
                                                       returned_rows) {
    returned_ids <- as.character(returned_ids)
    valid_returned <- !is.na(returned_ids) & nzchar(returned_ids)
    valid_ids <- returned_ids[valid_returned]
    duplicate_ids <- unique(valid_ids[duplicated(valid_ids)])
    missing_ids <- setdiff(expected_ids, valid_ids)
    unexpected_ids <- setdiff(unique(valid_ids), expected_ids)
    default_sequential <-
        identical(returned_ids, as.character(seq_len(returned_rows))) &&
        !identical(returned_ids, expected_ids)

    stop(
        "MissBayes feature-identity mismatch: submitted ",
        length(expected_ids), " feature identifiers but received ",
        returned_rows, " rows with ", length(returned_ids),
        " row identifiers. Default sequential row names: ",
        if (default_sequential) "yes" else "no", ". ",
        "Duplicate identifiers: [",
        .format_missbayes_feature_ids(duplicate_ids),
        "]. Missing submitted identifiers: [",
        .format_missbayes_feature_ids(missing_ids),
        "]. Unexpected returned identifiers: [",
        .format_missbayes_feature_ids(unexpected_ids),
        "]. Blank or missing returned identifiers: ",
        sum(!valid_returned), ". Positional mapping is not permitted; ",
        "the pinned MissBayes contract requires preservation of submitted ",
        "feature identifiers."
    )
}

.extract_missbayes_raw_table <- function(raw_output, prepared) {
    comparison_name <- prepared$comparison_snapshot$name
    if (is.data.frame(raw_output)) {
        raw <- raw_output
    } else if (is.list(raw_output)) {
        if (comparison_name %in% names(raw_output)) {
            raw <- raw_output[[comparison_name]]
        } else if (length(raw_output) == 1L) {
            raw <- raw_output[[1L]]
        } else {
            stop("MissBayes output does not contain the selected comparison.")
        }
    } else {
        stop("MissBayes output must be a data frame or a named list of tables.")
    }
    if (!is.data.frame(raw)) {
        stop("The selected MissBayes output must be a data frame.")
    }

    expected_ids <- prepared$estimable_feature_ids
    returned_ids <- rownames(raw)
    identity_matches <-
        nrow(raw) == length(expected_ids) &&
        length(returned_ids) == nrow(raw) &&
        !anyNA(returned_ids) &&
        all(nzchar(returned_ids)) &&
        !anyDuplicated(returned_ids) &&
        setequal(returned_ids, expected_ids)
    if (!identity_matches) {
        .stop_missbayes_feature_identity_mismatch(
            expected_ids,
            returned_ids,
            nrow(raw)
        )
    }

    # Always map by verified identifiers, even when MissBayes already returned
    # the submitted order. This prevents an accidental positional contract.
    raw <- raw[match(expected_ids, returned_ids), , drop = FALSE]
    raw
}

normalize_missbayes_output <- function(raw_output, prepared) {
    if (!inherits(prepared, "polystest_missbayes_input")) {
        stop("prepared must be created by prepare_missbayes_input().")
    }
    raw <- .extract_missbayes_raw_table(raw_output, prepared)
    required <- c(
        "HDI_Low", "HDI_High", "Median", "pLtCompVal",
        "pLtROPE", "pInROPE", "pGtROPE", "Convergence"
    )
    missing_fields <- setdiff(required, names(raw))
    if (length(missing_fields) > 0L) {
        stop(
            "MissBayes output is missing fields: ",
            paste(missing_fields, collapse = ", "), "."
        )
    }
    optional <- c("ESS", "MCSE", "max_rhat")
    for (field in optional) {
        if (!(field %in% names(raw))) {
            raw[[field]] <- NA_real_
        }
    }

    result <- data.frame(
        feature_id = prepared$feature_ids,
        comparison = prepared$comparison_snapshot$name,
        posterior_median_log2_fc = NA_real_,
        hdi_95_lower = NA_real_,
        hdi_95_upper = NA_real_,
        probability_below_rope = NA_real_,
        probability_within_rope = NA_real_,
        probability_above_rope = NA_real_,
        decision = NA_character_,
        posterior_error_probability = NA_real_,
        directional_local_fdr = NA_real_,
        minimum_sign_tail_probability = NA_real_,
        ess = NA_real_,
        mcse = NA_real_,
        rhat_max = NA_real_,
        convergence = NA_character_,
        fit_status = ifelse(
            prepared$all_missing,
            "not_estimable",
            "fit_failed"
        ),
        stringsAsFactors = FALSE
    )

    if (nrow(raw) > 0L) {
        numeric_fields <- c(
            "HDI_Low", "HDI_High", "Median", "pLtCompVal",
            "pLtROPE", "pInROPE", "pGtROPE", "ESS", "MCSE", "max_rhat"
        )
        for (field in numeric_fields) {
            raw[[field]] <- suppressWarnings(as.numeric(raw[[field]]))
        }
        core_fields <- c(
            "HDI_Low", "HDI_High", "Median", "pLtCompVal",
            "pLtROPE", "pInROPE", "pGtROPE"
        )
        core_values <- as.matrix(raw[, core_fields, drop = FALSE])
        complete_core <- apply(core_values, 1L, function(x) {
            all(is.finite(x))
        })
        result_rows <- match(rownames(raw), result$feature_id)
        estimated_rows <- result_rows[complete_core]
        estimated_raw <- raw[complete_core, , drop = FALSE]

        if (nrow(estimated_raw) > 0L) {
            raw_probabilities <- as.matrix(estimated_raw[, c(
                "pLtROPE", "pInROPE", "pGtROPE"
            ), drop = FALSE])
            if (any(raw_probabilities < 0 | raw_probabilities > 100)) {
                stop("MissBayes ROPE probabilities must be percentages in [0, 100].")
            }
            probabilities <- raw_probabilities / 100
            if (any(abs(rowSums(probabilities) - 1) > 1e-8)) {
                stop("MissBayes ROPE probabilities do not sum to 100 percent.")
            }
            if (any(estimated_raw$pLtCompVal < 0 |
                    estimated_raw$pLtCompVal > 0.5)) {
                stop("MissBayes pLtCompVal must be on its documented [0, 0.5] scale.")
            }

            result$posterior_median_log2_fc[estimated_rows] <-
                estimated_raw$Median
            result$hdi_95_lower[estimated_rows] <- estimated_raw$HDI_Low
            result$hdi_95_upper[estimated_rows] <- estimated_raw$HDI_High
            result$probability_below_rope[estimated_rows] <- probabilities[, 1L]
            result$probability_within_rope[estimated_rows] <- probabilities[, 2L]
            result$probability_above_rope[estimated_rows] <- probabilities[, 3L]
            result$minimum_sign_tail_probability[estimated_rows] <-
                estimated_raw$pLtCompVal
            result$ess[estimated_rows] <- estimated_raw$ESS
            result$mcse[estimated_rows] <- estimated_raw$MCSE
            result$rhat_max[estimated_rows] <- estimated_raw$max_rhat
            result$convergence[estimated_rows] <-
                as.character(estimated_raw$Convergence)
            result$fit_status[estimated_rows] <- "estimated"
            result$decision[estimated_rows] <- "uncertain"

            call_boundary <- 1 - prepared$alpha
            is_up <- probabilities[, 3L] >= call_boundary
            is_down <- probabilities[, 1L] >= call_boundary
            is_unchanged <- probabilities[, 2L] >= call_boundary
            call_count <- is_up + is_down + is_unchanged

            up_rows <- estimated_rows[is_up & call_count == 1L]
            down_rows <- estimated_rows[is_down & call_count == 1L]
            unchanged_rows <-
                estimated_rows[is_unchanged & call_count == 1L]

            result$decision[up_rows] <- "up"
            result$posterior_error_probability[up_rows] <-
                1 - result$probability_above_rope[up_rows]
            result$directional_local_fdr[up_rows] <-
                result$posterior_error_probability[up_rows]

            result$decision[down_rows] <- "down"
            result$posterior_error_probability[down_rows] <-
                1 - result$probability_below_rope[down_rows]
            result$directional_local_fdr[down_rows] <-
                result$posterior_error_probability[down_rows]

            result$decision[unchanged_rows] <- "practically_unchanged"
            result$posterior_error_probability[unchanged_rows] <-
                1 - result$probability_within_rope[unchanged_rows]
            result$directional_local_fdr[unchanged_rows] <- NA_real_
        }
    }

    directional <- result$decision %in% c("up", "down")
    estimated_bayesian_directional_fdr <- if (any(directional)) {
        mean(result$posterior_error_probability[directional])
    } else {
        NA_real_
    }
    estimated <- result$fit_status == "estimated"
    convergence <- tolower(trimws(result$convergence))
    summary <- list(
        estimated_bayesian_directional_fdr =
            estimated_bayesian_directional_fdr,
        directional_call_count = sum(directional),
        up_count = sum(result$decision == "up", na.rm = TRUE),
        down_count = sum(result$decision == "down", na.rm = TRUE),
        practically_unchanged_count =
            sum(result$decision == "practically_unchanged", na.rm = TRUE),
        uncertain_count = sum(
            estimated & result$decision == "uncertain",
            na.rm = TRUE
        ),
        not_estimable_count = sum(result$fit_status == "not_estimable"),
        fit_failed_count = sum(result$fit_status == "fit_failed"),
        poor_convergence_count = sum(
            estimated & convergence == "poor",
            na.rm = TRUE
        ),
        moderate_convergence_count = sum(
            estimated & convergence == "moderate",
            na.rm = TRUE
        )
    )

    output <- list(raw = raw, results = result, summary = summary)
    class(output) <- c("polystest_missbayes_result", "list")
    output
}

run_missbayes_model <- function(prepared, analysis_function = NULL) {
    if (!inherits(prepared, "polystest_missbayes_input")) {
        stop("prepared must be created by prepare_missbayes_input().")
    }
    if (is.null(analysis_function)) {
        if (!requireNamespace("missBayes", quietly = TRUE)) {
            stop(
                "The optional package 'missBayes' is not installed. ",
                "Use the polystest-missbayes-dev image."
            )
        }
        analysis_function <- getExportedValue("missBayes", "BayesMissingModel")
    }
    if (!is.function(analysis_function)) {
        stop("analysis_function must be a function.")
    }

    if (nrow(prepared$values) == 0L) {
        raw <- .empty_missbayes_raw(character())
        return(normalize_missbayes_output(raw, prepared))
    }
    if (!is.null(prepared$seed)) {
        set.seed(prepared$seed)
    }
    settings <- prepared$settings
    raw <- analysis_function(
        values = prepared$values,
        groups = prepared$groups,
        comparisons = prepared$comparison,
        filter4NAs = settings$filter4NAs,
        threshold = settings$threshold,
        parallel = settings$parallel,
        ROPE = prepared$rope,
        n.adapt = settings$n.adapt,
        burn.in = settings$burn.in,
        n.iter = settings$n.iter,
        n.chains = settings$n.chains,
        mcmcDiag = settings$mcmcDiag
    )
    normalize_missbayes_output(raw, prepared)
}
