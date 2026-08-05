# Presentation and export helpers for the Shiny MissBayes workflow.
#
# These helpers operate on ordinary values and completed Stage 4 envelopes. The
# Shiny UI never becomes the durable source for run settings or results.

missbayes_comparison_choices <- function(all_comparisons) {
    if (is.null(all_comparisons) || length(all_comparisons) == 0L) {
        return(data.frame(
            value = character(),
            label = character(),
            reference = character(),
            target = character(),
            stringsAsFactors = FALSE
        ))
    }
    if (!(is.matrix(all_comparisons) || is.data.frame(all_comparisons)) ||
        ncol(all_comparisons) != 2L || nrow(all_comparisons) < 1L) {
        return(data.frame(
            value = character(),
            label = character(),
            reference = character(),
            target = character(),
            stringsAsFactors = FALSE
        ))
    }

    reference <- trimws(as.character(all_comparisons[, 1L]))
    target <- trimws(as.character(all_comparisons[, 2L]))
    valid <- !is.na(reference) & nzchar(reference) &
        !is.na(target) & nzchar(target) & reference != target
    reference <- reference[valid]
    target <- target[valid]
    if (length(reference) == 0L) {
        return(data.frame(
            value = character(),
            label = character(),
            reference = character(),
            target = character(),
            stringsAsFactors = FALSE
        ))
    }

    identity <- paste(reference, target, sep = "\r")
    keep <- !duplicated(identity)
    reference <- reference[keep]
    target <- target[keep]
    data.frame(
        value = paste0("comparison_", seq_along(reference)),
        label = paste0(target, "_vs_", reference),
        reference = reference,
        target = target,
        stringsAsFactors = FALSE
    )
}

missbayes_resolve_comparison <- function(all_comparisons, selection) {
    choices <- missbayes_comparison_choices(all_comparisons)
    if (!is.character(selection) || length(selection) != 1L ||
        is.na(selection) || !nzchar(selection)) {
        stop("Select exactly one valid MissBayes comparison.")
    }
    row <- match(selection, choices$value)
    if (is.na(row)) {
        stop(
            "The selected MissBayes comparison is no longer available. ",
            "Select a current comparison and try again."
        )
    }
    list(
        reference = choices$reference[[row]],
        target = choices$target[[row]],
        name = choices$label[[row]]
    )
}

validate_missbayes_ui_rope_half_width <- function(value) {
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
        !is.finite(value) || value <= 0) {
        stop("MissBayes ROPE half-width must be a positive finite value.")
    }
    as.numeric(value)
}

validate_missbayes_ui_alpha <- function(value) {
    validate_missbayes_task_alpha(value)
}

missbayes_stage5_run_settings <- function(rope_half_width) {
    rope_half_width <- validate_missbayes_ui_rope_half_width(rope_half_width)
    settings <- missbayes_stage4_settings()
    settings$ROPE <- c(-rope_half_width, rope_half_width)
    validate_missbayes_task_settings(settings)
}

prepare_missbayes_stage5_run <- function(
    state,
    experiment_input,
    all_comparisons,
    selection,
    paired,
    rope_half_width,
    alpha,
    requested_seed = missbayes_stage4_seed()
) {
    if (isTRUE(paired)) {
        stop("MissBayes does not support paired designs; the run is blocked.")
    }
    comparison <- missbayes_resolve_comparison(all_comparisons, selection)
    settings <- missbayes_stage5_run_settings(rope_half_width)
    alpha <- validate_missbayes_ui_alpha(alpha)
    missbayes_prepare_run(
        state = state,
        experiment_input = experiment_input,
        comparison_snapshot = comparison,
        paired = paired,
        settings = settings,
        alpha = alpha,
        requested_seed = requested_seed
    )
}

.missbayes_result_parameters <- function(result) {
    if (!is.list(result)) {
        stop("A completed MissBayes result is required.")
    }
    settings <- result$settings
    if (!is.list(settings)) {
        settings <- missbayes_stage4_settings()
    }
    metadata <- result$metadata
    if (!is.list(metadata)) {
        metadata <- list()
    }
    rope <- metadata$rope
    if (is.null(rope)) {
        rope <- settings$ROPE
    }
    rope <- validate_missbayes_task_settings(
        utils::modifyList(missbayes_stage4_settings(), list(ROPE = rope))
    )$ROPE
    alpha <- metadata$alpha
    if (is.null(alpha)) {
        alpha <- result$alpha
    }
    if (is.null(alpha)) {
        alpha <- missbayes_stage5_default_alpha()
    }
    alpha <- validate_missbayes_task_alpha(alpha)

    comparison <- result$comparison
    if (!is.list(comparison) ||
        !all(c("reference", "target", "name") %in% names(comparison))) {
        stop("The MissBayes result comparison metadata is incomplete.")
    }
    list(
        comparison = comparison,
        rope = rope,
        rope_half_width = rope[[2L]],
        alpha = alpha,
        settings = settings,
        metadata = metadata
    )
}

missbayes_result_summary <- function(result) {
    if (!is.list(result) || !is.data.frame(result$table)) {
        stop("A completed MissBayes result table is required.")
    }
    table <- result$table
    adapter <- result$adapter_summary
    if (!is.list(adapter)) {
        adapter <- list()
    }
    count <- function(name, fallback) {
        value <- adapter[[name]]
        if (is.null(value)) fallback else as.integer(value)
    }
    decision <- if ("decision" %in% names(table)) table$decision else NA_character_
    fit_status <- if ("fit_status" %in% names(table)) {
        table$fit_status
    } else {
        rep(NA_character_, nrow(table))
    }
    convergence <- if ("convergence" %in% names(table)) {
        tolower(trimws(table$convergence))
    } else {
        rep(NA_character_, nrow(table))
    }
    directional <- decision %in% c("up", "down")
    posterior_error <- if ("posterior_error_probability" %in% names(table)) {
        table$posterior_error_probability
    } else {
        rep(NA_real_, nrow(table))
    }
    directional_fdr <- adapter$estimated_bayesian_directional_fdr
    if (is.null(directional_fdr)) {
        directional_fdr <- if (any(directional)) {
            mean(posterior_error[directional], na.rm = TRUE)
        } else {
            NA_real_
        }
    }

    list(
        estimated_count = sum(fit_status == "estimated", na.rm = TRUE),
        not_estimable_count = count(
            "not_estimable_count",
            sum(fit_status == "not_estimable", na.rm = TRUE)
        ),
        fit_failed_count = count(
            "fit_failed_count",
            sum(fit_status == "fit_failed", na.rm = TRUE)
        ),
        poor_convergence_count = count(
            "poor_convergence_count",
            sum(fit_status == "estimated" & convergence == "poor", na.rm = TRUE)
        ),
        moderate_convergence_count = count(
            "moderate_convergence_count",
            sum(
                fit_status == "estimated" & convergence == "moderate",
                na.rm = TRUE
            )
        ),
        up_count = count("up_count", sum(decision == "up", na.rm = TRUE)),
        down_count = count("down_count", sum(decision == "down", na.rm = TRUE)),
        practically_unchanged_count = count(
            "practically_unchanged_count",
            sum(decision == "practically_unchanged", na.rm = TRUE)
        ),
        uncertain_count = count(
            "uncertain_count",
            sum(fit_status == "estimated" & decision == "uncertain", na.rm = TRUE)
        ),
        estimated_bayesian_directional_fdr = as.numeric(directional_fdr)
    )
}

missbayes_status_view <- function(state, active_payload = NULL,
                                  input_error = NULL) {
    state <- .validate_missbayes_state(state)
    has_result <- !is.null(state$result)
    result_is_stale <- has_result &&
        (!identical(state$status, "success") || isTRUE(state$stale))
    headline <- switch(
        state$status,
        idle = if (has_result) {
            "MissBayes has not been run for the current experiment."
        } else {
            "MissBayes has not yet been run."
        },
        running = "MissBayes analysis is running.",
        success = "MissBayes analysis completed successfully.",
        error = "MissBayes analysis failed."
    )
    message <- switch(
        state$status,
        idle = "Choose one comparison, a ROPE half-width, and a posterior-error cutoff to begin.",
        running = "The model is running in the background; percentage progress is not available.",
        success = "The table and CSV contain all original features.",
        error = state$error
    )
    if (!is.null(input_error)) {
        message <- input_error
    }

    parameters <- NULL
    if (identical(state$status, "running") && is.list(active_payload)) {
        parameters <- list(
            comparison = active_payload$snapshot$comparison,
            rope = active_payload$settings$ROPE,
            rope_half_width = active_payload$settings$ROPE[[2L]],
            alpha = active_payload$alpha
        )
    } else if (has_result) {
        parameters <- .missbayes_result_parameters(state$result)
    }
    list(
        status = state$status,
        headline = headline,
        message = message,
        has_result = has_result,
        stale = result_is_stale,
        parameters = parameters,
        summary = if (has_result) missbayes_result_summary(state$result) else NULL
    )
}

missbayes_display_table <- function(result) {
    if (!is.list(result) || !is.data.frame(result$table)) {
        stop("A completed MissBayes result table is required.")
    }
    fields <- c(
        feature_id = "Feature ID",
        fit_status = "Fit status",
        decision = "Decision",
        posterior_median_log2_fc = "Median log2FC",
        hdi_95_lower = "95% HDI low",
        hdi_95_upper = "95% HDI high",
        probability_above_rope = "Probability up (above ROPE)",
        probability_below_rope = "Probability down (below ROPE)",
        probability_within_rope = "Probability within ROPE",
        posterior_error_probability = "Posterior error probability",
        directional_local_fdr = "Bayesian directional local FDR",
        convergence = "Convergence",
        ess = "ESS",
        mcse = "MCSE",
        rhat_max = "Max R-hat",
        minimum_sign_tail_probability =
            "Minimum sign-tail probability (MissBayes)"
    )
    present <- names(fields)[names(fields) %in% names(result$table)]
    output <- result$table[, present, drop = FALSE]
    names(output) <- unname(fields[present])
    rownames(output) <- NULL
    output
}

.missbayes_export_scalar <- function(value) {
    if (is.null(value) || length(value) == 0L) NA else value[[1L]]
}

missbayes_csv_export <- function(result) {
    if (!is.list(result) || !is.data.frame(result$table)) {
        stop("A completed MissBayes result table is required.")
    }
    parameters <- .missbayes_result_parameters(result)
    table <- result$table
    if ("directional_local_fdr" %in% names(table)) {
        names(table)[names(table) == "directional_local_fdr"] <-
            "bayesian_directional_local_fdr"
    }
    settings <- parameters$settings
    metadata <- parameters$metadata
    rows <- nrow(table)
    repeat_value <- function(value) rep(.missbayes_export_scalar(value), rows)
    export_metadata <- data.frame(
        comparison_identity = repeat_value(parameters$comparison$name),
        reference_condition = repeat_value(parameters$comparison$reference),
        target_condition = repeat_value(parameters$comparison$target),
        rope_lower = repeat_value(parameters$rope[[1L]]),
        rope_upper = repeat_value(parameters$rope[[2L]]),
        rope_half_width = repeat_value(parameters$rope_half_width),
        posterior_error_cutoff_alpha = repeat_value(parameters$alpha),
        run_id = repeat_value(result$run_id),
        experiment_id = repeat_value(result$experiment_id),
        seed = repeat_value(metadata$requested_seed),
        missbayes_version = repeat_value(metadata$missbayes_package_version),
        r_version = repeat_value(metadata$r_version),
        jags_version = repeat_value(metadata$jags_version),
        filter4NAs = repeat_value(settings$filter4NAs),
        threshold = repeat_value(settings$threshold),
        n_adapt = repeat_value(settings$n.adapt),
        burn_in = repeat_value(settings$burn.in),
        n_iter = repeat_value(settings$n.iter),
        n_chains = repeat_value(settings$n.chains),
        diagnostics_enabled = repeat_value(settings$mcmcDiag),
        worker_missbayes_parallel = repeat_value(settings$parallel),
        stringsAsFactors = FALSE
    )
    output <- cbind(table, export_metadata, stringsAsFactors = FALSE)
    rownames(output) <- NULL
    output
}

missbayes_csv_filename <- function(result, time = Sys.time()) {
    parameters <- .missbayes_result_parameters(result)
    comparison <- gsub(
        "[^A-Za-z0-9._-]+",
        "-",
        parameters$comparison$name
    )
    paste0(
        "MissBayes_", comparison, "_",
        format(time, "%Y%m%d-%H%M%S", tz = "UTC"), ".csv"
    )
}
