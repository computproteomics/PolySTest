# Background execution helpers for the optional MissBayes workflow.
#
# The Shiny process owns runtime setup and state transitions. A mirai daemon
# receives only copied, ordinary-R snapshot/settings values and returns a
# structured outcome carrying the Stage 3 run and experiment identities.

.missbayes_compute_profile <- "polystest_missbayes"
.missbayes_worker_environment <- "POLYSTEST_MISSBAYES_WORKERS"
.missbayes_stage4_requested_seed <- 20260731L
.missbayes_stage5_default_alpha <- 0.05

.missbayes_runtime_state <- new.env(parent = emptyenv())
.missbayes_runtime_state$initialized <- FALSE
.missbayes_runtime_state$workers <- NULL

missbayes_stage4_settings <- function() {
    list(
        filter4NAs = FALSE,
        threshold = 0,
        ROPE = c(-0.2, 0.2),
        n.adapt = 1000L,
        burn.in = 500L,
        n.iter = 10000L,
        n.chains = 2L,
        mcmcDiag = TRUE,
        parallel = FALSE
    )
}

missbayes_stage4_seed <- function() {
    .missbayes_stage4_requested_seed
}

missbayes_stage5_default_alpha <- function() {
    .missbayes_stage5_default_alpha
}

validate_missbayes_task_alpha <- function(alpha) {
    if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) ||
        !is.finite(alpha) || alpha <= 0 || alpha >= 0.5) {
        stop(
            "MissBayes alpha must be a finite value greater than 0 and ",
            "less than 0.5."
        )
    }
    as.numeric(alpha)
}

validate_missbayes_task_settings <- function(settings) {
    fixed <- missbayes_stage4_settings()
    if (!is.list(settings) || is.null(names(settings)) ||
        !setequal(names(settings), names(fixed)) ||
        length(settings) != length(fixed)) {
        stop("Stage 4 MissBayes settings must contain exactly the fixed fields.")
    }
    settings <- settings[names(fixed)]

    logical_fields <- c("filter4NAs", "mcmcDiag", "parallel")
    for (field in logical_fields) {
        if (!is.logical(settings[[field]]) ||
            length(settings[[field]]) != 1L ||
            is.na(settings[[field]]) ||
            !identical(settings[[field]], fixed[[field]])) {
            stop("Stage 4 MissBayes setting ", field, " is fixed.")
        }
    }
    if (!is.numeric(settings$threshold) || length(settings$threshold) != 1L ||
        is.na(settings$threshold) || !is.finite(settings$threshold) ||
        settings$threshold != 0) {
        stop("Stage 4 MissBayes threshold is fixed at 0.")
    }
    if (!is.numeric(settings$ROPE) || length(settings$ROPE) != 2L ||
        anyNA(settings$ROPE) || any(!is.finite(settings$ROPE)) ||
        settings$ROPE[[1L]] >= 0 || settings$ROPE[[2L]] <= 0 ||
        !isTRUE(all.equal(
            abs(as.numeric(settings$ROPE[[1L]])),
            as.numeric(settings$ROPE[[2L]]),
            tolerance = sqrt(.Machine$double.eps)
        ))) {
        stop(
            "MissBayes ROPE must contain two finite values symmetric around ",
            "zero, with a negative lower bound and positive upper bound."
        )
    }

    integer_fields <- c("n.adapt", "burn.in", "n.iter", "n.chains")
    for (field in integer_fields) {
        value <- settings[[field]]
        if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
            !is.finite(value) || value != as.integer(value) ||
            as.integer(value) != fixed[[field]]) {
            stop("Stage 4 MissBayes setting ", field, " is fixed.")
        }
        settings[[field]] <- as.integer(value)
    }

    settings$threshold <- 0
    settings$ROPE <- as.numeric(settings$ROPE)
    settings
}

.missbayes_plain_object <- function(object, depth = 0L) {
    if (depth > 100L || isS4(object)) {
        return(FALSE)
    }
    object_type <- typeof(object)
    if (object_type %in% c(
        "closure", "builtin", "special", "environment", "externalptr",
        "weakref", "symbol", "language", "promise"
    )) {
        return(FALSE)
    }
    attributes_are_plain <- function(value) {
        object_attributes <- attributes(value)
        is.null(object_attributes) || all(vapply(
            unname(object_attributes),
            .missbayes_plain_object,
            logical(1),
            depth = depth + 1L
        ))
    }
    if (is.null(object) || is.atomic(object)) {
        return(attributes_are_plain(object))
    }
    if (!is.list(object)) {
        return(FALSE)
    }
    values_are_plain <- all(vapply(
        object,
        .missbayes_plain_object,
        logical(1),
        depth = depth + 1L
    ))
    values_are_plain && attributes_are_plain(object)
}

validate_missbayes_task_snapshot <- function(snapshot) {
    required <- c(
        "quantitative_data", "feature_ids", "sample_names",
        "sample_metadata", "condition_labels", "replicate_labels",
        "comparison", "paired", "experiment_metadata", "experiment_id",
        "run_id"
    )
    if (!inherits(snapshot, "polystest_missbayes_snapshot") ||
        !all(required %in% names(snapshot))) {
        stop("The MissBayes worker requires a validated Stage 3 snapshot.")
    }
    if (!.missbayes_plain_object(snapshot)) {
        stop("The MissBayes worker snapshot must contain ordinary R objects only.")
    }

    validated <- .create_missbayes_snapshot_from_parts(
        quantitative_data = snapshot$quantitative_data,
        sample_metadata = snapshot$sample_metadata,
        experiment_metadata = snapshot$experiment_metadata,
        comparison_snapshot = snapshot$comparison,
        paired = snapshot$paired,
        experiment_id = snapshot$experiment_id,
        run_id = snapshot$run_id
    )
    identity_fields <- c(
        "feature_ids", "sample_names", "condition_labels",
        "replicate_labels", "comparison", "paired", "experiment_id",
        "run_id"
    )
    mismatched <- identity_fields[!vapply(
        identity_fields,
        function(field) identical(snapshot[[field]], validated[[field]]),
        logical(1)
    )]
    if (length(mismatched) > 0L) {
        stop(
            "The MissBayes worker snapshot has inconsistent fields: ",
            paste(mismatched, collapse = ", "), "."
        )
    }
    validated
}

create_missbayes_task_payload <- function(
    snapshot,
    settings = missbayes_stage4_settings(),
    requested_seed = missbayes_stage4_seed(),
    alpha = missbayes_stage5_default_alpha()
) {
    snapshot <- validate_missbayes_task_snapshot(snapshot)
    settings <- validate_missbayes_task_settings(settings)
    alpha <- validate_missbayes_task_alpha(alpha)
    requested_seed <- .validate_missbayes_seed(requested_seed)
    if (is.null(requested_seed)) {
        stop("Stage 4 MissBayes requires an explicit reproducibility seed.")
    }

    payload <- list(
        snapshot = snapshot,
        settings = settings,
        requested_seed = requested_seed,
        alpha = alpha
    )
    if (!.missbayes_plain_object(payload)) {
        stop("The MissBayes task payload must contain ordinary R objects only.")
    }
    class(payload) <- c("polystest_missbayes_task_payload", "list")
    payload
}

missbayes_prepare_run <- function(
    state,
    experiment_input,
    comparison_snapshot,
    paired,
    settings = missbayes_stage4_settings(),
    requested_seed = missbayes_stage4_seed(),
    alpha = missbayes_stage5_default_alpha()
) {
    state <- .validate_missbayes_state(state)
    if (state$run_id == .Machine$integer.max) {
        stop("MissBayes run_id cannot be incremented further.")
    }
    snapshot <- create_missbayes_snapshot(
        experiment_input = experiment_input,
        comparison_snapshot = comparison_snapshot,
        paired = paired,
        experiment_id = state$experiment_id,
        run_id = state$run_id + 1L
    )
    payload <- create_missbayes_task_payload(
        snapshot = snapshot,
        settings = settings,
        alpha = alpha,
        requested_seed = requested_seed
    )
    list(
        state = missbayes_begin_run(state, snapshot),
        payload = payload
    )
}

.missbayes_snapshot_experiment <- function(snapshot) {
    experiment <- SummarizedExperiment::SummarizedExperiment(
        assays = list(quant = snapshot$quantitative_data),
        colData = S4Vectors::DataFrame(snapshot$sample_metadata)
    )
    S4Vectors::metadata(experiment) <- snapshot$experiment_metadata
    experiment
}

.missbayes_package_version <- function(package) {
    if (!requireNamespace(package, quietly = TRUE)) {
        return(NA_character_)
    }
    as.character(utils::packageVersion(package))
}

.missbayes_source_revision <- function() {
    installed_revision <- NULL
    if (requireNamespace("missBayes", quietly = TRUE)) {
        installed_revision <- tryCatch(
            utils::packageDescription("missBayes")[["RemoteSha"]],
            error = function(error) NULL
        )
    }
    if (!is.null(installed_revision) && nzchar(installed_revision)) {
        return(installed_revision)
    }
    contract_revision <- tryCatch(
        utils::packageDescription("PolySTest")[[
            "Config/PolySTest/missBayes-commit"
        ]],
        error = function(error) NULL
    )
    if (is.null(contract_revision) || !nzchar(contract_revision)) {
        return(NA_character_)
    }
    contract_revision
}

.missbayes_jags_version <- function() {
    if (!requireNamespace("rjags", quietly = TRUE)) {
        return(NA_character_)
    }
    jags_version <- getExportedValue("rjags", "jags.version")
    tryCatch(
        as.character(jags_version()),
        error = function(error) NA_character_
    )
}

.missbayes_task_diagnostics <- function(adapter_result) {
    status_counts <- table(
        factor(
            adapter_result$results$fit_status,
            levels = c("estimated", "fit_failed", "not_estimable")
        )
    )
    list(
        raw_fields = names(adapter_result$raw),
        raw_row_count = nrow(adapter_result$raw),
        result_row_count = nrow(adapter_result$results),
        fit_status_counts = as.list(as.integer(status_counts)) |>
            stats::setNames(names(status_counts))
    )
}

run_missbayes_task <- function(
    snapshot,
    settings,
    requested_seed,
    alpha = missbayes_stage5_default_alpha()
) {
    snapshot <- validate_missbayes_task_snapshot(snapshot)
    settings <- validate_missbayes_task_settings(settings)
    alpha <- validate_missbayes_task_alpha(alpha)
    requested_seed <- .validate_missbayes_seed(requested_seed)
    if (is.null(requested_seed)) {
        stop("Stage 4 MissBayes requires an explicit reproducibility seed.")
    }

    started_at <- Sys.time()
    adapter_settings <- settings[names(missbayes_default_settings())]
    prepared <- prepare_missbayes_input(
        experiment_input = .missbayes_snapshot_experiment(snapshot),
        comparison_snapshot = snapshot$comparison,
        paired = snapshot$paired,
        rope_half_width = settings$ROPE[[2L]],
        alpha = alpha,
        seed = requested_seed,
        settings = adapter_settings
    )
    adapter_result <- run_missbayes_model(prepared)
    completed_at <- Sys.time()

    envelope <- list(
        status = "success",
        run_id = snapshot$run_id,
        experiment_id = snapshot$experiment_id,
        comparison = .copy_missbayes_object(snapshot$comparison),
        table = adapter_result$results,
        adapter_summary = adapter_result$summary,
        adapter_diagnostics = .missbayes_task_diagnostics(adapter_result),
        settings = settings,
        alpha = alpha,
        metadata = list(
            requested_seed = requested_seed,
            rope = settings$ROPE,
            rope_half_width = settings$ROPE[[2L]],
            alpha = alpha,
            missbayes_package_version = .missbayes_package_version("missBayes"),
            missbayes_source_revision = .missbayes_source_revision(),
            r_version = R.version.string,
            jags_version = .missbayes_jags_version(),
            mcmc_settings = settings[c(
                "n.adapt", "burn.in", "n.iter", "n.chains", "mcmcDiag",
                "parallel"
            )],
            reproducibility_scope = paste(
                "The requested seed is recorded for this run; reproducibility",
                "is not claimed across different software or runtime environments."
            )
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
            ))
        )
    )
    class(envelope) <- c("polystest_missbayes_task_result", "list")
    envelope
}

missbayes_safe_error_message <- function(error) {
    message <- if (inherits(error, "condition")) {
        conditionMessage(error)
    } else if (is.character(error) && length(error) == 1L &&
               !is.na(error) && nzchar(error)) {
        error
    } else {
        "MissBayes background execution failed."
    }
    message <- trimws(gsub("[[:space:]]+", " ", message))
    if (!nzchar(message)) {
        message <- "MissBayes background execution failed."
    }
    if (nchar(message, type = "chars") > 500L) {
        message <- paste0(substr(message, 1L, 497L), "...")
    }
    message
}

.missbayes_task_error_outcome <- function(snapshot, error) {
    comparison <- if (is.list(snapshot$comparison)) {
        .copy_missbayes_object(snapshot$comparison)
    } else {
        NULL
    }
    outcome <- list(
        status = "error",
        run_id = .validate_missbayes_snapshot_id(
            snapshot$run_id,
            "MissBayes worker error run_id"
        ),
        experiment_id = .validate_missbayes_snapshot_id(
            snapshot$experiment_id,
            "MissBayes worker error experiment_id"
        ),
        comparison = comparison,
        error = missbayes_safe_error_message(error)
    )
    class(outcome) <- c("polystest_missbayes_task_error", "list")
    outcome
}

run_missbayes_task_outcome <- function(
    snapshot,
    settings,
    requested_seed,
    alpha = missbayes_stage5_default_alpha()
) {
    tryCatch(
        run_missbayes_task(
            snapshot = snapshot,
            settings = settings,
            alpha = alpha,
            requested_seed = requested_seed
        ),
        error = function(error) .missbayes_task_error_outcome(snapshot, error)
    )
}

missbayes_accept_task_outcome <- function(state, outcome) {
    if (!is.list(outcome) ||
        !all(c("status", "run_id", "experiment_id") %in% names(outcome))) {
        stop("MissBayes task outcome is incomplete.")
    }
    if (identical(outcome$status, "success")) {
        return(missbayes_accept_success(state, outcome))
    }
    if (identical(outcome$status, "error")) {
        if (!is.character(outcome$error) || length(outcome$error) != 1L ||
            is.na(outcome$error) || !nzchar(outcome$error)) {
            stop("MissBayes task error outcome requires a clean error message.")
        }
        return(missbayes_accept_error(
            state,
            outcome$run_id,
            outcome$experiment_id,
            outcome$error
        ))
    }
    stop("MissBayes task outcome status must be success or error.")
}

missbayes_worker_count <- function(
    value = Sys.getenv(.missbayes_worker_environment, unset = "")
) {
    if (!is.character(value) || length(value) != 1L || is.na(value)) {
        return(1L)
    }
    value <- trimws(value)
    if (!grepl("^[1-9][0-9]*$", value)) {
        return(1L)
    }
    parsed <- suppressWarnings(as.numeric(value))
    if (!is.finite(parsed) || parsed > .Machine$integer.max) {
        return(1L)
    }
    as.integer(parsed)
}

.require_missbayes_background_runtime <- function() {
    if (!requireNamespace("mirai", quietly = TRUE)) {
        stop(
            "The optional package 'mirai' is required for background ",
            "MissBayes execution."
        )
    }
    if (!exists(
        "ExtendedTask",
        envir = asNamespace("shiny"),
        inherits = FALSE
    )) {
        stop("This Shiny installation does not provide ExtendedTask.")
    }
    if (!requireNamespace("promises", quietly = TRUE)) {
        stop("Shiny's promises dependency is required for background tasks.")
    }
    invisible(TRUE)
}

configure_missbayes_runtime <- function(
    workers = missbayes_worker_count()
) {
    .require_missbayes_background_runtime()
    if (!is.numeric(workers) || length(workers) != 1L || is.na(workers) ||
        !is.finite(workers) || workers <= 0 ||
        workers != as.integer(workers)) {
        stop("MissBayes worker count must be a positive integer.")
    }
    workers <- as.integer(workers)
    if (isTRUE(.missbayes_runtime_state$initialized)) {
        return(list(
            available = TRUE,
            workers = .missbayes_runtime_state$workers,
            compute_profile = .missbayes_compute_profile
        ))
    }

    mirai::daemons(
        n = workers,
        dispatcher = TRUE,
        .compute = .missbayes_compute_profile
    )
    .missbayes_runtime_state$workers <- workers
    .missbayes_runtime_state$initialized <- TRUE
    list(
        available = TRUE,
        workers = workers,
        compute_profile = .missbayes_compute_profile
    )
}

missbayes_runtime_status <- function() {
    list(
        initialized = isTRUE(.missbayes_runtime_state$initialized),
        workers = .missbayes_runtime_state$workers,
        compute_profile = .missbayes_compute_profile,
        worker_environment = .missbayes_worker_environment
    )
}

.missbayes_resolved_promise <- function(value) {
    resolve <- getExportedValue("promises", "promise_resolve")
    resolve(value)
}

submit_missbayes_task <- function(payload) {
    if (!inherits(payload, "polystest_missbayes_task_payload")) {
        stop("payload must be created by create_missbayes_task_payload().")
    }
    payload <- create_missbayes_task_payload(
        snapshot = payload$snapshot,
        settings = payload$settings,
        alpha = payload$alpha,
        requested_seed = payload$requested_seed
    )
    runtime <- missbayes_runtime_status()
    if (!isTRUE(runtime$initialized)) {
        stop("The MissBayes background runtime has not been configured.")
    }

    submission_error <- NULL
    task <- tryCatch(
        mirai::mirai(
            PolySTest:::run_missbayes_task_outcome(
                snapshot = worker_snapshot,
                settings = worker_settings,
                alpha = worker_alpha,
                requested_seed = worker_seed
            ),
            worker_snapshot = payload$snapshot,
            worker_settings = payload$settings,
            worker_alpha = payload$alpha,
            worker_seed = payload$requested_seed,
            .compute = .missbayes_compute_profile
        ),
        error = function(error) {
            submission_error <<- error
            NULL
        }
    )
    if (is.null(task)) {
        return(.missbayes_resolved_promise(
            .missbayes_task_error_outcome(
                payload$snapshot,
                submission_error
            )
        ))
    }

    as_promise <- getExportedValue("promises", "as.promise")
    then <- getExportedValue("promises", "then")
    then(
        as_promise(task),
        onFulfilled = identity,
        onRejected = function(error) {
            .missbayes_task_error_outcome(payload$snapshot, error)
        }
    )
}
