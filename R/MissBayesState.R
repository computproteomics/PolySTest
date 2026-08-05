# Internal state and snapshot helpers for the future MissBayes workflow.
#
# These functions deliberately operate on ordinary R objects. Shiny owns the
# reactive containers, but snapshots and state transitions remain independently
# testable and serializable for the later background-execution stage.

.copy_missbayes_object <- function(object) {
    unserialize(serialize(object, NULL, version = 3L))
}

clone_missbayes_experiment_input <- function(experiment_input) {
    if (!methods::is(experiment_input, "SummarizedExperiment")) {
        stop("A clean SummarizedExperiment is required for MissBayes.")
    }
    .copy_missbayes_object(experiment_input)
}

.validate_missbayes_snapshot_id <- function(value, label) {
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
        !is.finite(value) || value <= 0 || value != as.integer(value)) {
        stop(label, " must be a positive integer.")
    }
    as.integer(value)
}

.create_missbayes_snapshot_from_parts <- function(quantitative_data,
                                                    sample_metadata,
                                                    experiment_metadata,
                                                    comparison_snapshot,
                                                    paired,
                                                    experiment_id,
                                                    run_id) {
    if (isTRUE(paired)) {
        stop(
            "MissBayes does not support paired designs; the run is blocked."
        )
    }
    if (!identical(paired, FALSE)) {
        stop("The paired-design flag must be explicitly TRUE or FALSE.")
    }
    if (!is.matrix(quantitative_data) || !is.numeric(quantitative_data)) {
        stop("The clean MissBayes quantitative assay must be a numeric matrix.")
    }

    feature_ids <- rownames(quantitative_data)
    if (is.null(feature_ids) || anyNA(feature_ids) ||
        any(!nzchar(trimws(feature_ids))) || anyDuplicated(feature_ids)) {
        stop("MissBayes feature identifiers must be unique and non-empty.")
    }
    sample_names <- colnames(quantitative_data)
    if (is.null(sample_names) || anyNA(sample_names) ||
        any(!nzchar(trimws(sample_names))) || anyDuplicated(sample_names)) {
        stop("MissBayes sample names must be unique and non-empty.")
    }

    if (!is.data.frame(sample_metadata)) {
        stop("MissBayes sample metadata must be a data frame.")
    }
    if (nrow(sample_metadata) != ncol(quantitative_data)) {
        stop("Sample metadata rows must match quantitative assay columns.")
    }
    if (is.null(rownames(sample_metadata)) ||
        !identical(rownames(sample_metadata), sample_names)) {
        stop("Sample metadata row names must match assay sample names in order.")
    }
    if (!("Condition" %in% names(sample_metadata))) {
        stop("Sample metadata must contain a Condition column.")
    }

    condition_labels <- as.character(sample_metadata$Condition)
    if (length(condition_labels) != ncol(quantitative_data) ||
        anyNA(condition_labels) || any(!nzchar(trimws(condition_labels)))) {
        stop("Conditions must align with assay columns and be non-empty.")
    }
    available_conditions <- unique(condition_labels)
    comparison <- validate_missbayes_comparison_snapshot(
        comparison_snapshot,
        available_conditions
    )

    replicate_labels <- NULL
    if ("Replicate" %in% names(sample_metadata)) {
        replicate_labels <- as.character(sample_metadata$Replicate)
        if (length(replicate_labels) != ncol(quantitative_data) ||
            anyNA(replicate_labels) ||
            any(!nzchar(trimws(replicate_labels)))) {
            stop(
                "Replicate labels must align with assay columns and be non-empty."
            )
        }
    }

    experiment_id <- .validate_missbayes_snapshot_id(
        experiment_id,
        "MissBayes experiment_id"
    )
    run_id <- .validate_missbayes_snapshot_id(run_id, "MissBayes run_id")

    values <- matrix(
        as.numeric(quantitative_data),
        nrow = nrow(quantitative_data),
        ncol = ncol(quantitative_data),
        dimnames = dimnames(quantitative_data)
    )
    metadata_copy <- .copy_missbayes_object(sample_metadata)
    experiment_metadata <- .copy_missbayes_object(experiment_metadata)

    snapshot <- list(
        quantitative_data = values,
        feature_ids = as.character(feature_ids),
        sample_names = as.character(sample_names),
        sample_metadata = metadata_copy,
        condition_labels = condition_labels,
        replicate_labels = replicate_labels,
        comparison = comparison,
        paired = FALSE,
        experiment_metadata = experiment_metadata,
        experiment_id = experiment_id,
        run_id = run_id
    )
    class(snapshot) <- c("polystest_missbayes_snapshot", "list")
    snapshot
}

create_missbayes_snapshot <- function(experiment_input,
                                      comparison_snapshot,
                                      paired,
                                      experiment_id,
                                      run_id) {
    if (is.null(experiment_input)) {
        stop("A clean experiment is required for a MissBayes snapshot.")
    }
    if (!methods::is(experiment_input, "SummarizedExperiment")) {
        stop("MissBayes experiment input must be a SummarizedExperiment.")
    }
    if (!("quant" %in% SummarizedExperiment::assayNames(experiment_input))) {
        stop("MissBayes experiment input must contain an assay named 'quant'.")
    }

    quantitative_data <- SummarizedExperiment::assay(
        experiment_input,
        "quant"
    )
    sample_metadata <- as.data.frame(
        SummarizedExperiment::colData(experiment_input),
        stringsAsFactors = FALSE
    )
    experiment_metadata <- S4Vectors::metadata(experiment_input)

    .create_missbayes_snapshot_from_parts(
        quantitative_data = quantitative_data,
        sample_metadata = sample_metadata,
        experiment_metadata = experiment_metadata,
        comparison_snapshot = comparison_snapshot,
        paired = paired,
        experiment_id = experiment_id,
        run_id = run_id
    )
}

new_missbayes_state <- function() {
    list(
        result = NULL,
        status = "idle",
        error = NULL,
        run_id = 0L,
        experiment_id = 0L,
        snapshot = NULL,
        stale = FALSE
    )
}

.validate_missbayes_state <- function(state) {
    required <- c(
        "result", "status", "error", "run_id", "experiment_id",
        "snapshot", "stale"
    )
    if (!is.list(state) || !all(required %in% names(state))) {
        stop("MissBayes state is incomplete.")
    }
    if (!identical(length(state$status), 1L) ||
        !(state$status %in% c("idle", "running", "success", "error"))) {
        stop("MissBayes state has an invalid status.")
    }
    for (field in c("run_id", "experiment_id")) {
        value <- state[[field]]
        if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
            !is.finite(value) || value < 0 || value != as.integer(value)) {
            stop("MissBayes state ", field, " must be a non-negative integer.")
        }
    }
    if (!is.logical(state$stale) || length(state$stale) != 1L ||
        is.na(state$stale)) {
        stop("MissBayes state stale must be TRUE or FALSE.")
    }
    state$run_id <- as.integer(state$run_id)
    state$experiment_id <- as.integer(state$experiment_id)
    state
}

missbayes_register_experiment <- function(state) {
    state <- .validate_missbayes_state(state)
    if (state$experiment_id == .Machine$integer.max) {
        stop("MissBayes experiment_id cannot be incremented further.")
    }
    state$experiment_id <- state$experiment_id + 1L
    state$status <- "idle"
    state["error"] <- list(NULL)
    state["snapshot"] <- list(NULL)
    state$stale <- !is.null(state$result)
    state
}

missbayes_begin_run <- function(state, snapshot) {
    state <- .validate_missbayes_state(state)
    if (!inherits(snapshot, "polystest_missbayes_snapshot")) {
        stop("snapshot must be created by create_missbayes_snapshot().")
    }
    if (!identical(snapshot$experiment_id, state$experiment_id)) {
        stop("MissBayes snapshot experiment_id is not current.")
    }
    if (snapshot$run_id <= state$run_id) {
        stop("MissBayes snapshot run_id must be newer than the current run.")
    }

    state$run_id <- snapshot$run_id
    state$status <- "running"
    state["error"] <- list(NULL)
    state$snapshot <- .copy_missbayes_object(snapshot)
    state
}

run_missbayes_mock <- function(snapshot, force_failure = FALSE) {
    if (!inherits(snapshot, "polystest_missbayes_snapshot")) {
        stop("snapshot must be created by create_missbayes_snapshot().")
    }
    if (!is.logical(force_failure) || length(force_failure) != 1L ||
        is.na(force_failure)) {
        stop("force_failure must be TRUE or FALSE.")
    }
    if (force_failure) {
        stop("Forced MissBayes mock failure.")
    }

    target_columns <- snapshot$condition_labels == snapshot$comparison$target
    reference_columns <-
        snapshot$condition_labels == snapshot$comparison$reference
    target_mean <- rowMeans(
        snapshot$quantitative_data[, target_columns, drop = FALSE],
        na.rm = TRUE
    )
    reference_mean <- rowMeans(
        snapshot$quantitative_data[, reference_columns, drop = FALSE],
        na.rm = TRUE
    )
    mock_effect <- target_mean - reference_mean
    mock_effect[!is.finite(mock_effect)] <- NA_real_

    result <- list(
        run_id = snapshot$run_id,
        experiment_id = snapshot$experiment_id,
        comparison = .copy_missbayes_object(snapshot$comparison),
        table = data.frame(
            feature_id = snapshot$feature_ids,
            mock_effect = unname(mock_effect),
            stringsAsFactors = FALSE
        )
    )
    class(result) <- c("polystest_missbayes_mock_result", "list")
    result
}

.missbayes_result_is_current <- function(state, run_id, experiment_id) {
    identical(state$status, "running") &&
        identical(as.integer(run_id), state$run_id) &&
        identical(as.integer(experiment_id), state$experiment_id)
}

missbayes_accept_success <- function(state, result) {
    state <- .validate_missbayes_state(state)
    if (!is.list(result) ||
        !all(c("run_id", "experiment_id") %in% names(result))) {
        stop("MissBayes result must contain run_id and experiment_id.")
    }
    run_id <- .validate_missbayes_snapshot_id(
        result$run_id,
        "MissBayes result run_id"
    )
    experiment_id <- .validate_missbayes_snapshot_id(
        result$experiment_id,
        "MissBayes result experiment_id"
    )
    if (!.missbayes_result_is_current(state, run_id, experiment_id)) {
        return(state)
    }

    state$result <- .copy_missbayes_object(result)
    state$status <- "success"
    state["error"] <- list(NULL)
    state$stale <- FALSE
    state
}

.missbayes_error_message <- function(error) {
    if (inherits(error, "condition")) {
        return(conditionMessage(error))
    }
    if (is.character(error) && length(error) == 1L &&
        !is.na(error) && nzchar(error)) {
        return(error)
    }
    stop("MissBayes error must be a condition or a non-empty message.")
}

missbayes_accept_error <- function(state, run_id, experiment_id, error) {
    state <- .validate_missbayes_state(state)
    run_id <- .validate_missbayes_snapshot_id(
        run_id,
        "MissBayes error run_id"
    )
    experiment_id <- .validate_missbayes_snapshot_id(
        experiment_id,
        "MissBayes error experiment_id"
    )
    if (!.missbayes_result_is_current(state, run_id, experiment_id)) {
        return(state)
    }

    state$status <- "error"
    state$error <- .missbayes_error_message(error)
    state$stale <- !is.null(state$result)
    state
}
