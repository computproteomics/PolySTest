# Explicit posterior-refit helpers for the optional MissBayes workflow.
#
# A posterior plot is a separate stochastic fit for one named feature. It uses
# retained table-result metadata and a copied clean experiment snapshot, then
# transfers a worker-local PNG back to Shiny as raw bytes. It never consumes or
# changes the normalized Stage 5 table result.

.missbayes_stage6_plot_requested_seed <- 20260804L

missbayes_stage6_plot_seed <- function() {
    .missbayes_stage6_plot_requested_seed
}

.validate_missbayes_plot_counter <- function(value, label) {
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
        !is.finite(value) || value < 0 || value > .Machine$integer.max ||
        value != as.integer(value)) {
        stop(label, " must be a non-negative integer.")
    }
    as.integer(value)
}

.validate_missbayes_plot_feature_id <- function(feature_id) {
    feature_id <- as.character(feature_id)
    if (length(feature_id) != 1L || is.na(feature_id) || !nzchar(feature_id)) {
        stop("Select exactly one MissBayes feature.")
    }
    feature_id
}

missbayes_selected_feature_id <- function(display_table, selected_rows) {
    if (!is.numeric(selected_rows) || length(selected_rows) != 1L ||
        is.na(selected_rows) || !is.finite(selected_rows) ||
        selected_rows != as.integer(selected_rows)) {
        return(NULL)
    }
    selected_row <- as.integer(selected_rows)
    if (!is.data.frame(display_table) || selected_row < 1L ||
        selected_row > nrow(display_table)) {
        return(NULL)
    }
    id_column <- if ("Feature ID" %in% names(display_table)) {
        "Feature ID"
    } else if ("feature_id" %in% names(display_table)) {
        "feature_id"
    } else {
        return(NULL)
    }
    feature_id <- as.character(display_table[[id_column]][[selected_row]])
    if (length(feature_id) != 1L || is.na(feature_id) || !nzchar(feature_id)) {
        return(NULL)
    }
    feature_id
}

.missbayes_plot_result_metadata <- function(result, available_conditions) {
    if (!is.list(result) || !identical(result$status, "success") ||
        !is.data.frame(result$table)) {
        stop("A retained successful MissBayes table result is required.")
    }
    for (field in c("run_id", "experiment_id")) {
        if (is.null(result[[field]])) {
            stop("The retained MissBayes result identity is incomplete.")
        }
    }
    run_id <- .validate_missbayes_snapshot_id(
        result$run_id,
        "Retained MissBayes run_id"
    )
    experiment_id <- .validate_missbayes_snapshot_id(
        result$experiment_id,
        "Retained MissBayes experiment_id"
    )

    if (!all(c("feature_id", "fit_status") %in% names(result$table))) {
        stop("The retained MissBayes result lacks feature identity or fit status.")
    }
    result_ids <- as.character(result$table$feature_id)
    if (anyNA(result_ids) || any(!nzchar(result_ids)) ||
        anyDuplicated(result_ids)) {
        stop("The retained MissBayes feature identifiers are not unique.")
    }

    comparison <- validate_missbayes_comparison_snapshot(
        result$comparison,
        available_conditions
    )
    if (!is.list(result$comparison) ||
        !identical(as.character(result$comparison$name), comparison$name)) {
        stop("The retained MissBayes comparison identity is inconsistent.")
    }
    settings <- validate_missbayes_task_settings(result$settings)
    if (!is.list(result$metadata) || is.null(result$metadata$rope)) {
        stop("The retained MissBayes result does not record its ROPE.")
    }
    metadata_settings <- settings
    metadata_settings$ROPE <- result$metadata$rope
    metadata_rope <- validate_missbayes_task_settings(metadata_settings)$ROPE
    if (!isTRUE(all.equal(
        metadata_rope,
        settings$ROPE,
        tolerance = sqrt(.Machine$double.eps)
    ))) {
        stop("The retained MissBayes ROPE metadata is inconsistent.")
    }
    alpha <- result$metadata$alpha
    if (is.null(alpha)) {
        alpha <- result$alpha
    }
    alpha <- validate_missbayes_task_alpha(alpha)

    list(
        run_id = run_id,
        experiment_id = experiment_id,
        comparison = comparison,
        settings = settings,
        rope = settings$ROPE,
        alpha = alpha
    )
}

.missbayes_plot_eligibility_or_stop <- function(
    missbayes_state,
    experiment_input,
    selected_feature_id
) {
    missbayes_state <- .validate_missbayes_state(missbayes_state)
    feature_id <- .validate_missbayes_plot_feature_id(selected_feature_id)
    if (is.null(missbayes_state$result)) {
        stop("Run MissBayes successfully before generating a posterior plot.")
    }
    if (!methods::is(experiment_input, "SummarizedExperiment") ||
        !("quant" %in% SummarizedExperiment::assayNames(experiment_input))) {
        stop("A clean experiment is required for the posterior refit.")
    }

    values <- SummarizedExperiment::assay(experiment_input, "quant")
    feature_matches <- which(rownames(values) == feature_id)
    if (length(feature_matches) != 1L) {
        stop("The selected feature does not map uniquely to the clean experiment.")
    }
    sample_data <- as.data.frame(
        SummarizedExperiment::colData(experiment_input),
        stringsAsFactors = FALSE
    )
    if (!("Condition" %in% names(sample_data))) {
        stop("The clean experiment lacks condition metadata.")
    }
    available_conditions <- unique(as.character(sample_data$Condition))
    metadata <- .missbayes_plot_result_metadata(
        missbayes_state$result,
        available_conditions
    )

    result_rows <- which(
        as.character(missbayes_state$result$table$feature_id) == feature_id
    )
    if (length(result_rows) != 1L) {
        stop("The selected feature does not map uniquely to the retained result.")
    }
    fit_status <- as.character(
        missbayes_state$result$table$fit_status[[result_rows]]
    )
    if (!identical(fit_status, "estimated")) {
        stop(
            "Only rows with fit_status == 'estimated' can be refitted for a plot."
        )
    }

    stale <- isTRUE(missbayes_state$stale) ||
        !identical(missbayes_state$status, "success") ||
        !identical(metadata$experiment_id, missbayes_state$experiment_id)
    list(
        feature_id = feature_id,
        result_row = result_rows,
        fit_status = fit_status,
        source_result_stale = stale,
        result_metadata = metadata
    )
}

missbayes_plot_eligibility <- function(
    missbayes_state,
    experiment_input,
    selected_feature_id
) {
    error <- NULL
    details <- tryCatch(
        .missbayes_plot_eligibility_or_stop(
            missbayes_state,
            experiment_input,
            selected_feature_id
        ),
        error = function(condition) {
            error <<- condition
            NULL
        }
    )
    if (!is.null(error)) {
        return(list(
            eligible = FALSE,
            reason = missbayes_safe_error_message(error),
            feature_id = if (is.null(selected_feature_id)) {
                NULL
            } else {
                as.character(selected_feature_id)
            },
            source_result_stale = FALSE,
            result_metadata = NULL
        ))
    }
    c(list(eligible = TRUE, reason = NULL), details)
}

new_missbayes_plot_state <- function(experiment_id = 0L) {
    experiment_id <- .validate_missbayes_plot_counter(
        experiment_id,
        "MissBayes posterior-plot experiment_id"
    )
    list(
        status = "idle",
        error = NULL,
        plot = NULL,
        feature_id = NULL,
        plot_run_id = 0L,
        experiment_id = experiment_id,
        source_missbayes_run_id = NULL,
        source_missbayes_experiment_id = NULL,
        comparison = NULL,
        rope = NULL,
        seed = NULL,
        source_result_stale = FALSE,
        stale = FALSE
    )
}

.validate_missbayes_plot_state <- function(state) {
    required <- c(
        "status", "error", "plot", "feature_id", "plot_run_id",
        "experiment_id", "source_missbayes_run_id",
        "source_missbayes_experiment_id", "comparison", "rope", "seed",
        "source_result_stale", "stale"
    )
    if (!is.list(state) || !all(required %in% names(state))) {
        stop("MissBayes posterior-plot state is incomplete.")
    }
    if (length(state$status) != 1L ||
        !(state$status %in% c("idle", "running", "success", "error"))) {
        stop("MissBayes posterior-plot state has an invalid status.")
    }
    state$plot_run_id <- .validate_missbayes_plot_counter(
        state$plot_run_id,
        "MissBayes posterior plot_run_id"
    )
    state$experiment_id <- .validate_missbayes_plot_counter(
        state$experiment_id,
        "MissBayes posterior-plot experiment_id"
    )
    if (!is.logical(state$stale) || length(state$stale) != 1L ||
        is.na(state$stale)) {
        stop("MissBayes posterior-plot stale must be TRUE or FALSE.")
    }
    if (!is.logical(state$source_result_stale) ||
        length(state$source_result_stale) != 1L ||
        is.na(state$source_result_stale)) {
        stop("MissBayes source-result stale must be TRUE or FALSE.")
    }
    state
}

missbayes_plot_register_experiment <- function(state, experiment_id) {
    state <- .validate_missbayes_plot_state(state)
    experiment_id <- .validate_missbayes_plot_counter(
        experiment_id,
        "MissBayes posterior-plot experiment_id"
    )
    state$status <- "idle"
    state["error"] <- list(NULL)
    state["plot"] <- list(NULL)
    state["feature_id"] <- list(NULL)
    state$experiment_id <- experiment_id
    state["source_missbayes_run_id"] <- list(NULL)
    state["source_missbayes_experiment_id"] <- list(NULL)
    state["comparison"] <- list(NULL)
    state["rope"] <- list(NULL)
    state["seed"] <- list(NULL)
    state$source_result_stale <- FALSE
    state$stale <- FALSE
    state
}

create_missbayes_plot_payload <- function(
    snapshot,
    feature_id,
    settings,
    alpha,
    requested_seed,
    plot_run_id,
    source_missbayes_run_id,
    source_missbayes_experiment_id,
    source_result_stale
) {
    snapshot <- validate_missbayes_task_snapshot(snapshot)
    feature_id <- .validate_missbayes_plot_feature_id(feature_id)
    if (sum(snapshot$feature_ids == feature_id) != 1L) {
        stop("The plot feature must map uniquely to its clean snapshot.")
    }
    settings <- validate_missbayes_task_settings(settings)
    alpha <- validate_missbayes_task_alpha(alpha)
    requested_seed <- .validate_missbayes_seed(requested_seed)
    if (is.null(requested_seed)) {
        stop("The MissBayes posterior refit requires an explicit seed.")
    }
    plot_run_id <- .validate_missbayes_snapshot_id(
        plot_run_id,
        "MissBayes posterior plot_run_id"
    )
    source_missbayes_run_id <- .validate_missbayes_snapshot_id(
        source_missbayes_run_id,
        "Source MissBayes run_id"
    )
    source_missbayes_experiment_id <- .validate_missbayes_snapshot_id(
        source_missbayes_experiment_id,
        "Source MissBayes experiment_id"
    )
    if (!is.logical(source_result_stale) ||
        length(source_result_stale) != 1L || is.na(source_result_stale)) {
        stop("source_result_stale must be TRUE or FALSE.")
    }

    payload <- list(
        snapshot = snapshot,
        feature_id = feature_id,
        settings = settings,
        alpha = alpha,
        requested_seed = requested_seed,
        plot_run_id = plot_run_id,
        source_missbayes_run_id = source_missbayes_run_id,
        source_missbayes_experiment_id = source_missbayes_experiment_id,
        source_result_stale = source_result_stale
    )
    if (!.missbayes_plain_object(payload)) {
        stop("The posterior-refit payload must contain ordinary R objects only.")
    }
    class(payload) <- c("polystest_missbayes_plot_payload", "list")
    payload
}

missbayes_plot_begin <- function(state, payload) {
    state <- .validate_missbayes_plot_state(state)
    if (!inherits(payload, "polystest_missbayes_plot_payload")) {
        stop("payload must be created by create_missbayes_plot_payload().")
    }
    if (!identical(payload$snapshot$experiment_id, state$experiment_id)) {
        stop("The posterior-refit payload is from a different experiment.")
    }
    if (payload$plot_run_id <= state$plot_run_id) {
        stop("MissBayes posterior plot_run_id must be newer than the current run.")
    }
    state$status <- "running"
    state["error"] <- list(NULL)
    state$feature_id <- payload$feature_id
    state$plot_run_id <- payload$plot_run_id
    state$source_missbayes_run_id <- payload$source_missbayes_run_id
    state$source_missbayes_experiment_id <-
        payload$source_missbayes_experiment_id
    state$comparison <- .copy_missbayes_object(payload$snapshot$comparison)
    state$rope <- payload$settings$ROPE
    state$seed <- payload$requested_seed
    state$source_result_stale <- payload$source_result_stale
    state$stale <- !is.null(state$plot) || payload$source_result_stale
    state
}

prepare_missbayes_plot_run <- function(
    plot_state,
    missbayes_state,
    experiment_input,
    selected_feature_id,
    requested_seed = missbayes_stage6_plot_seed()
) {
    plot_state <- .validate_missbayes_plot_state(plot_state)
    missbayes_state <- .validate_missbayes_state(missbayes_state)
    if (!identical(plot_state$experiment_id, missbayes_state$experiment_id)) {
        stop("Posterior-plot and MissBayes experiment identities differ.")
    }
    if (plot_state$plot_run_id == .Machine$integer.max) {
        stop("MissBayes posterior plot_run_id cannot be incremented further.")
    }
    eligible <- .missbayes_plot_eligibility_or_stop(
        missbayes_state,
        experiment_input,
        selected_feature_id
    )
    metadata <- eligible$result_metadata
    snapshot <- create_missbayes_snapshot(
        experiment_input = experiment_input,
        comparison_snapshot = metadata$comparison,
        paired = FALSE,
        experiment_id = missbayes_state$experiment_id,
        run_id = metadata$run_id
    )
    payload <- create_missbayes_plot_payload(
        snapshot = snapshot,
        feature_id = eligible$feature_id,
        settings = metadata$settings,
        alpha = metadata$alpha,
        requested_seed = requested_seed,
        plot_run_id = plot_state$plot_run_id + 1L,
        source_missbayes_run_id = metadata$run_id,
        source_missbayes_experiment_id = metadata$experiment_id,
        source_result_stale = eligible$source_result_stale
    )
    list(
        state = missbayes_plot_begin(plot_state, payload),
        payload = payload
    )
}

validate_missbayes_plotpost_api <- function(plot_function) {
    if (!is.function(plot_function)) {
        stop("MissBayes plotPost must be a function.")
    }
    required <- c(
        "values", "id", "groups", "contrast", "threshold", "ROPE",
        "n.adapt", "burn.in", "n.iter", "n.chains"
    )
    missing_arguments <- setdiff(required, names(formals(plot_function)))
    if (length(missing_arguments) > 0L) {
        stop(
            "The pinned MissBayes plotPost API is missing arguments: ",
            paste(missing_arguments, collapse = ", "), "."
        )
    }
    invisible(TRUE)
}

.capture_missbayes_plot_png <- function(
    draw_plot,
    tempfile_factory = tempfile
) {
    if (!is.function(draw_plot) || !is.function(tempfile_factory)) {
        stop("Plot capture requires callable draw and tempfile functions.")
    }
    plot_file <- tempfile_factory(fileext = ".png")
    device_number <- NA_integer_
    on.exit({
        open_devices <- grDevices::dev.list()
        if (!is.na(device_number) && device_number %in% open_devices) {
            try(grDevices::dev.off(which = device_number), silent = TRUE)
        }
        if (file.exists(plot_file)) {
            unlink(plot_file)
        }
    }, add = TRUE)

    grDevices::png(
        filename = plot_file,
        width = 1200L,
        height = 800L,
        units = "px",
        res = 144L
    )
    device_number <- grDevices::dev.cur()
    draw_plot()
    grDevices::dev.off(which = device_number)
    device_number <- NA_integer_

    file_size <- file.info(plot_file)$size
    if (length(file_size) != 1L || is.na(file_size) || file_size <= 0) {
        stop("MissBayes plotPost did not create a non-empty PNG.")
    }
    plot_png <- readBin(plot_file, what = "raw", n = as.integer(file_size))
    unlink(plot_file)
    list(
        plot_png = plot_png,
        temporary_file = plot_file,
        temporary_file_removed = !file.exists(plot_file)
    )
}

run_missbayes_plot_task <- function(
    payload,
    plot_function = NULL,
    tempfile_factory = tempfile
) {
    if (!inherits(payload, "polystest_missbayes_plot_payload")) {
        stop("payload must be created by create_missbayes_plot_payload().")
    }
    payload <- do.call(
        create_missbayes_plot_payload,
        unclass(payload)
    )
    if (is.null(plot_function)) {
        if (!requireNamespace("missBayes", quietly = TRUE)) {
            stop("The optional package 'missBayes' is required for plotting.")
        }
        plot_function <- getExportedValue("missBayes", "plotPost")
    }
    validate_missbayes_plotpost_api(plot_function)

    started_at <- Sys.time()
    adapter_settings <- payload$settings[names(missbayes_default_settings())]
    prepared <- prepare_missbayes_input(
        experiment_input = .missbayes_snapshot_experiment(payload$snapshot),
        comparison_snapshot = payload$snapshot$comparison,
        paired = FALSE,
        rope_half_width = payload$settings$ROPE[[2L]],
        alpha = payload$alpha,
        seed = payload$requested_seed,
        settings = adapter_settings
    )
    if (sum(prepared$estimable_feature_ids == payload$feature_id) != 1L) {
        stop("The selected feature is not estimable in the clean experiment.")
    }
    contrast <- paste(
        prepared$comparison_snapshot$target,
        prepared$comparison_snapshot$reference,
        sep = " - "
    )
    set.seed(payload$requested_seed)
    captured <- .capture_missbayes_plot_png(
        draw_plot = function() {
            plot_function(
                values = prepared$values,
                id = payload$feature_id,
                groups = prepared$groups,
                contrast = contrast,
                threshold = payload$settings$threshold,
                compVal = 0,
                ROPE = payload$settings$ROPE,
                n.adapt = payload$settings$n.adapt,
                burn.in = payload$settings$burn.in,
                n.iter = payload$settings$n.iter,
                n.chains = payload$settings$n.chains,
                xlab = paste0(
                    prepared$comparison_snapshot$target,
                    " - ", prepared$comparison_snapshot$reference,
                    " log2 fold change"
                ),
                main = paste0(
                    payload$feature_id, ": ",
                    prepared$comparison_snapshot$name
                )
            )
        },
        tempfile_factory = tempfile_factory
    )
    completed_at <- Sys.time()

    outcome <- list(
        status = "success",
        plot_run_id = payload$plot_run_id,
        experiment_id = payload$snapshot$experiment_id,
        source_missbayes_run_id = payload$source_missbayes_run_id,
        source_missbayes_experiment_id =
            payload$source_missbayes_experiment_id,
        source_result_stale = payload$source_result_stale,
        feature_id = payload$feature_id,
        comparison = .copy_missbayes_object(
            prepared$comparison_snapshot
        ),
        rope = payload$settings$ROPE,
        seed = payload$requested_seed,
        plot_png = captured$plot_png,
        metadata = list(
            fresh_refit = TRUE,
            reuses_table_posterior_samples = FALSE,
            contrast = contrast,
            threshold = payload$settings$threshold,
            n.adapt = payload$settings$n.adapt,
            burn.in = payload$settings$burn.in,
            n.iter = payload$settings$n.iter,
            n.chains = payload$settings$n.chains,
            missbayes_internal_parallel = FALSE,
            missbayes_package_version = .missbayes_package_version("missBayes"),
            missbayes_source_revision = .missbayes_source_revision()
        ),
        runtime = list(
            worker_pid = Sys.getpid(),
            started_at_utc = format(
                started_at,
                "%Y-%m-%dT%H:%M:%OS3Z",
                tz = "UTC"
            ),
            completed_at_utc = format(
                completed_at,
                "%Y-%m-%dT%H:%M:%OS3Z",
                tz = "UTC"
            ),
            elapsed_seconds = as.numeric(difftime(
                completed_at,
                started_at,
                units = "secs"
            )),
            temporary_file = captured$temporary_file,
            temporary_file_removed = captured$temporary_file_removed
        )
    )
    class(outcome) <- c("polystest_missbayes_plot_result", "list")
    outcome
}

.missbayes_plot_error_outcome <- function(payload, error) {
    outcome <- list(
        status = "error",
        plot_run_id = payload$plot_run_id,
        experiment_id = payload$snapshot$experiment_id,
        source_missbayes_run_id = payload$source_missbayes_run_id,
        source_missbayes_experiment_id =
            payload$source_missbayes_experiment_id,
        source_result_stale = payload$source_result_stale,
        feature_id = payload$feature_id,
        comparison = .copy_missbayes_object(payload$snapshot$comparison),
        rope = payload$settings$ROPE,
        seed = payload$requested_seed,
        error = missbayes_safe_error_message(error)
    )
    class(outcome) <- c("polystest_missbayes_plot_error", "list")
    outcome
}

run_missbayes_plot_task_outcome <- function(payload) {
    tryCatch(
        run_missbayes_plot_task(payload),
        error = function(error) .missbayes_plot_error_outcome(payload, error)
    )
}

.missbayes_plot_outcome_is_current <- function(state, outcome) {
    identical(state$status, "running") &&
        identical(as.integer(outcome$plot_run_id), state$plot_run_id) &&
        identical(as.integer(outcome$experiment_id), state$experiment_id)
}

missbayes_accept_plot_outcome <- function(state, outcome) {
    state <- .validate_missbayes_plot_state(state)
    if (!is.list(outcome) || !all(c(
        "status", "plot_run_id", "experiment_id", "feature_id",
        "source_missbayes_run_id", "source_missbayes_experiment_id"
    ) %in% names(outcome))) {
        stop("The MissBayes posterior-refit outcome is incomplete.")
    }
    if (!.missbayes_plot_outcome_is_current(state, outcome)) {
        return(state)
    }
    if (identical(outcome$status, "success")) {
        if (!is.raw(outcome$plot_png) || length(outcome$plot_png) == 0L) {
            stop("A successful posterior refit requires non-empty PNG bytes.")
        }
        state$plot <- .copy_missbayes_object(outcome)
        state$status <- "success"
        state["error"] <- list(NULL)
        state$feature_id <- outcome$feature_id
        state$source_missbayes_run_id <- outcome$source_missbayes_run_id
        state$source_missbayes_experiment_id <-
            outcome$source_missbayes_experiment_id
        state$comparison <- .copy_missbayes_object(outcome$comparison)
        state$rope <- outcome$rope
        state$seed <- outcome$seed
        state$source_result_stale <- outcome$source_result_stale
        state$stale <- isTRUE(outcome$source_result_stale)
        return(state)
    }
    if (identical(outcome$status, "error")) {
        state$status <- "error"
        state$error <- missbayes_safe_error_message(outcome$error)
        state$stale <- !is.null(state$plot)
        return(state)
    }
    stop("Posterior-refit outcome status must be success or error.")
}

missbayes_plot_status_view <- function(
    state,
    selected_feature_id = NULL,
    missbayes_state = NULL
) {
    state <- .validate_missbayes_plot_state(state)
    plot <- state$plot
    displayed_feature_id <- if (is.null(plot)) NULL else plot$feature_id
    selection_changed <- !is.null(plot) && !is.null(selected_feature_id) &&
        !identical(as.character(selected_feature_id), displayed_feature_id)
    source_changed <- FALSE
    source_state_stale <- FALSE
    if (!is.null(missbayes_state)) {
        missbayes_state <- .validate_missbayes_state(missbayes_state)
        source_state_stale <- !identical(missbayes_state$status, "success") ||
            isTRUE(missbayes_state$stale)
        if (!is.null(plot) && !is.null(missbayes_state$result)) {
            source_changed <- !identical(
                as.integer(plot$source_missbayes_run_id),
                as.integer(missbayes_state$result$run_id)
            ) || !identical(
                as.integer(plot$source_missbayes_experiment_id),
                as.integer(missbayes_state$result$experiment_id)
            )
        }
    }
    plot_stale <- !is.null(plot) && (
        isTRUE(state$stale) || isTRUE(plot$source_result_stale) ||
            selection_changed || source_changed || source_state_stale ||
            !identical(plot$experiment_id, state$experiment_id) ||
            !identical(state$status, "success")
    )

    headline <- switch(
        state$status,
        idle = "No posterior refit has been generated.",
        running = "Posterior refit running",
        success = "Posterior refit completed.",
        error = "Posterior refit failed."
    )
    message <- switch(
        state$status,
        idle = paste(
            "Select one estimated row and explicitly generate a new MCMC refit."
        ),
        running = paste(
            "MissBayes is refitting the requested feature in the background;",
            "no percentage estimate is available."
        ),
        success = paste(
            "This plot comes from a separate stochastic refit and may differ",
            "slightly from the summary table."
        ),
        error = state$error
    )
    list(
        status = state$status,
        headline = headline,
        message = message,
        requested_feature_id = state$feature_id,
        requested_comparison = state$comparison,
        requested_rope = state$rope,
        requested_seed = state$seed,
        requested_source_stale = state$source_result_stale,
        has_plot = !is.null(plot),
        plot = plot,
        displayed_feature_id = displayed_feature_id,
        selection_changed = selection_changed,
        plot_stale = plot_stale,
        source_changed = source_changed,
        source_state_stale = source_state_stale
    )
}

missbayes_plot_image_response <- function(plot_result, file = tempfile(
    fileext = ".png"
)) {
    if (!is.list(plot_result) || !is.raw(plot_result$plot_png) ||
        length(plot_result$plot_png) == 0L) {
        stop("A non-empty posterior PNG payload is required.")
    }
    writeBin(plot_result$plot_png, file)
    list(
        src = normalizePath(file, winslash = "/", mustWork = TRUE),
        contentType = "image/png",
        alt = paste0(
            "MissBayes posterior refit for ", plot_result$feature_id,
            ", ", plot_result$comparison$name
        )
    )
}

submit_missbayes_plot_task <- function(payload) {
    if (!inherits(payload, "polystest_missbayes_plot_payload")) {
        stop("payload must be created by create_missbayes_plot_payload().")
    }
    payload <- do.call(
        create_missbayes_plot_payload,
        unclass(payload)
    )
    runtime <- missbayes_runtime_status()
    if (!isTRUE(runtime$initialized)) {
        stop("The MissBayes background runtime has not been configured.")
    }

    submission_error <- NULL
    task <- tryCatch(
        mirai::mirai(
            PolySTest:::run_missbayes_plot_task_outcome(worker_payload),
            worker_payload = payload,
            .compute = .missbayes_compute_profile
        ),
        error = function(error) {
            submission_error <<- error
            NULL
        }
    )
    if (is.null(task)) {
        return(.missbayes_resolved_promise(
            .missbayes_plot_error_outcome(payload, submission_error)
        ))
    }

    as_promise <- getExportedValue("promises", "as.promise")
    then <- getExportedValue("promises", "then")
    then(
        as_promise(task),
        onFulfilled = identity,
        onRejected = function(error) {
            .missbayes_plot_error_outcome(payload, error)
        }
    )
}
