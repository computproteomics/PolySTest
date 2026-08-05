make_stage3_experiment <- function() {
    values <- matrix(
        c(
            1, 2, 3, 5, 6, 7,
            2, 3, 4, 4, 5, 6,
            NA, 1, 2, NA, 3, 4
        ),
        nrow = 3,
        byrow = TRUE,
        dimnames = list(
            paste0("feature_", 1:3),
            c("C1_1", "C2_1", "C1_2", "C2_2", "C1_3", "C2_3")
        )
    )
    sample_data <- data.frame(
        Condition = rep(c("C1", "C2"), 3),
        Replicate = rep(1:3, each = 2),
        row.names = colnames(values)
    )
    experiment <- SummarizedExperiment::SummarizedExperiment(
        assays = list(quant = values),
        colData = sample_data
    )
    S4Vectors::metadata(experiment) <- list(NumCond = 2L, NumReps = 3L)
    experiment
}

make_stage3_snapshot <- function(state, run_id = state$run_id + 1L) {
    PolySTest:::create_missbayes_snapshot(
        experiment_input = make_stage3_experiment(),
        comparison_snapshot = matrix(c("C1", "C2"), nrow = 1L),
        paired = FALSE,
        experiment_id = state$experiment_id,
        run_id = run_id
    )
}

test_that("clean experiment storage is independent from result-bearing state", {
    source_experiment <- make_stage3_experiment()
    clean_experiment <-
        PolySTest:::clone_missbayes_experiment_input(source_experiment)
    currse <- source_experiment

    SummarizedExperiment::assay(currse, "quant")[1L, 1L] <- 999
    SummarizedExperiment::rowData(currse)$FDR_PolySTest_C2_vs_C1 <- 0.01

    expect_identical(
        SummarizedExperiment::assay(clean_experiment, "quant")[1L, 1L],
        1
    )
    expect_false(
        "FDR_PolySTest_C2_vs_C1" %in%
            names(SummarizedExperiment::rowData(clean_experiment))
    )

    snapshot <- PolySTest:::create_missbayes_snapshot(
        clean_experiment,
        matrix(c("C1", "C2"), nrow = 1L),
        paired = FALSE,
        experiment_id = 1L,
        run_id = 1L
    )
    expect_identical(snapshot$quantitative_data[1L, 1L], 1)
    expect_false(any(grepl("^FDR", names(snapshot$sample_metadata))))
})

test_that("valid unpaired snapshot is complete, copied and directional", {
    experiment <- make_stage3_experiment()
    snapshot <- PolySTest:::create_missbayes_snapshot(
        experiment,
        matrix(
            c("C1", "C2"),
            nrow = 1L,
            dimnames = list(NULL, c("reference", "target"))
        ),
        paired = FALSE,
        experiment_id = 4L,
        run_id = 9L
    )

    expect_s3_class(snapshot, "polystest_missbayes_snapshot")
    expect_identical(snapshot$feature_ids, paste0("feature_", 1:3))
    expect_identical(snapshot$sample_names, colnames(snapshot$quantitative_data))
    expect_identical(snapshot$condition_labels, rep(c("C1", "C2"), 3))
    expect_identical(snapshot$replicate_labels, rep(as.character(1:3), each = 2))
    expect_identical(snapshot$comparison, list(
        reference = "C1",
        target = "C2",
        name = "C2_vs_C1"
    ))
    expect_identical(snapshot$paired, FALSE)
    expect_identical(snapshot$experiment_id, 4L)
    expect_identical(snapshot$run_id, 9L)

    SummarizedExperiment::assay(experiment, "quant")[1L, 1L] <- 999
    expect_identical(snapshot$quantitative_data[1L, 1L], 1)
})

test_that("snapshot rejects paired, missing and invalid comparisons", {
    experiment <- make_stage3_experiment()
    valid_comparison <- matrix(c("C1", "C2"), nrow = 1L)

    expect_error(
        PolySTest:::create_missbayes_snapshot(
            experiment,
            valid_comparison,
            paired = TRUE,
            experiment_id = 1L,
            run_id = 1L
        ),
        "does not support paired designs"
    )
    expect_error(
        PolySTest:::create_missbayes_snapshot(
            NULL,
            valid_comparison,
            paired = FALSE,
            experiment_id = 1L,
            run_id = 1L
        ),
        "clean experiment is required"
    )
    expect_error(
        PolySTest:::create_missbayes_snapshot(
            experiment,
            NULL,
            paired = FALSE,
            experiment_id = 1L,
            run_id = 1L
        ),
        "must supply reference and target"
    )
    expect_error(
        PolySTest:::create_missbayes_snapshot(
            experiment,
            matrix(c("C1", "missing"), nrow = 1L),
            paired = FALSE,
            experiment_id = 1L,
            run_id = 1L
        ),
        "unknown conditions"
    )
    expect_error(
        PolySTest:::create_missbayes_snapshot(
            experiment,
            matrix(c("C1", "C1"), nrow = 1L),
            paired = FALSE,
            experiment_id = 1L,
            run_id = 1L
        ),
        "must differ"
    )
    expect_error(
        PolySTest:::create_missbayes_snapshot(
            experiment,
            matrix(c("C1", "C2", "C2", "C1"), nrow = 2L, byrow = TRUE),
            paired = FALSE,
            experiment_id = 1L,
            run_id = 1L
        ),
        "exactly one pair"
    )
})

test_that("snapshot rejects invalid feature identities and metadata dimensions", {
    duplicated <- make_stage3_experiment()
    rownames(duplicated) <- c("feature_1", "feature_1", "feature_3")
    expect_error(
        PolySTest:::create_missbayes_snapshot(
            duplicated,
            matrix(c("C1", "C2"), nrow = 1L),
            paired = FALSE,
            experiment_id = 1L,
            run_id = 1L
        ),
        "feature identifiers must be unique"
    )

    experiment <- make_stage3_experiment()
    values <- SummarizedExperiment::assay(experiment, "quant")
    sample_data <- as.data.frame(SummarizedExperiment::colData(experiment))
    expect_error(
        PolySTest:::.create_missbayes_snapshot_from_parts(
            quantitative_data = values,
            sample_metadata = sample_data[-1L, , drop = FALSE],
            experiment_metadata = S4Vectors::metadata(experiment),
            comparison_snapshot = matrix(c("C1", "C2"), nrow = 1L),
            paired = FALSE,
            experiment_id = 1L,
            run_id = 1L
        ),
        "metadata rows must match"
    )

    misaligned <- sample_data
    rownames(misaligned) <- rev(rownames(misaligned))
    expect_error(
        PolySTest:::.create_missbayes_snapshot_from_parts(
            quantitative_data = values,
            sample_metadata = misaligned,
            experiment_metadata = S4Vectors::metadata(experiment),
            comparison_snapshot = matrix(c("C1", "C2"), nrow = 1L),
            paired = FALSE,
            experiment_id = 1L,
            run_id = 1L
        ),
        "row names must match"
    )
})

test_that("MissBayes state moves from idle through running to success", {
    state <- PolySTest:::new_missbayes_state()
    expect_identical(state$status, "idle")
    expect_null(state$result)
    expect_false(state$stale)

    state <- PolySTest:::missbayes_register_experiment(state)
    snapshot <- make_stage3_snapshot(state)
    running <- PolySTest:::missbayes_begin_run(state, snapshot)
    expect_identical(running$status, "running")
    expect_identical(running$run_id, 1L)
    expect_identical(running$experiment_id, 1L)
    expect_null(running$error)

    result <- PolySTest:::run_missbayes_mock(snapshot)
    success <- PolySTest:::missbayes_accept_success(running, result)
    expect_identical(success$status, "success")
    expect_identical(success$result$run_id, success$run_id)
    expect_identical(success$result$experiment_id, success$experiment_id)
    expect_identical(success$result$comparison$name, "C2_vs_C1")
    expect_equal(success$result$table$mock_effect, c(4 / 3, 2 / 3, 0))
    expect_null(success$error)
    expect_false(success$stale)
})

test_that("mock failure without a previous result leaves result NULL", {
    state <- PolySTest:::missbayes_register_experiment(
        PolySTest:::new_missbayes_state()
    )
    snapshot <- make_stage3_snapshot(state)
    running <- PolySTest:::missbayes_begin_run(state, snapshot)
    error <- tryCatch(
        PolySTest:::run_missbayes_mock(snapshot, force_failure = TRUE),
        error = identity
    )
    failed <- PolySTest:::missbayes_accept_error(
        running,
        snapshot$run_id,
        snapshot$experiment_id,
        error
    )

    expect_identical(failed$status, "error")
    expect_match(failed$error, "Forced MissBayes mock failure")
    expect_null(failed$result)
    expect_false(failed$stale)
})

test_that("failed rerun retains success and later success clears staleness", {
    state <- PolySTest:::missbayes_register_experiment(
        PolySTest:::new_missbayes_state()
    )
    first_snapshot <- make_stage3_snapshot(state)
    state <- PolySTest:::missbayes_begin_run(state, first_snapshot)
    state <- PolySTest:::missbayes_accept_success(
        state,
        PolySTest:::run_missbayes_mock(first_snapshot)
    )
    first_result <- state$result

    failed_snapshot <- make_stage3_snapshot(state)
    state <- PolySTest:::missbayes_begin_run(state, failed_snapshot)
    state <- PolySTest:::missbayes_accept_error(
        state,
        failed_snapshot$run_id,
        failed_snapshot$experiment_id,
        "forced rerun failure"
    )
    expect_identical(state$result, first_result)
    expect_true(state$stale)
    expect_identical(state$status, "error")

    recovery_snapshot <- make_stage3_snapshot(state)
    state <- PolySTest:::missbayes_begin_run(state, recovery_snapshot)
    state <- PolySTest:::missbayes_accept_success(
        state,
        PolySTest:::run_missbayes_mock(recovery_snapshot)
    )
    expect_identical(state$result$run_id, 3L)
    expect_false(state$stale)
    expect_identical(state$status, "success")
})

test_that("superseded run results are ignored", {
    state <- PolySTest:::missbayes_register_experiment(
        PolySTest:::new_missbayes_state()
    )
    old_snapshot <- make_stage3_snapshot(state)
    state <- PolySTest:::missbayes_begin_run(state, old_snapshot)
    old_result <- PolySTest:::run_missbayes_mock(old_snapshot)

    current_snapshot <- make_stage3_snapshot(state)
    current_state <- PolySTest:::missbayes_begin_run(state, current_snapshot)
    ignored <- PolySTest:::missbayes_accept_success(current_state, old_result)

    expect_identical(ignored, current_state)
    expect_identical(ignored$status, "running")
    expect_null(ignored$result)
})

test_that("results from an old experiment are ignored", {
    state <- PolySTest:::missbayes_register_experiment(
        PolySTest:::new_missbayes_state()
    )
    old_snapshot <- make_stage3_snapshot(state)
    old_result <- PolySTest:::run_missbayes_mock(old_snapshot)

    state <- PolySTest:::missbayes_register_experiment(state)
    current_snapshot <- make_stage3_snapshot(state)
    current_state <- PolySTest:::missbayes_begin_run(state, current_snapshot)
    ignored <- PolySTest:::missbayes_accept_success(current_state, old_result)

    expect_identical(ignored, current_state)
    expect_identical(ignored$experiment_id, 2L)
    expect_null(ignored$result)
})

test_that("loading a new experiment retains old result only as stale", {
    state <- PolySTest:::missbayes_register_experiment(
        PolySTest:::new_missbayes_state()
    )
    snapshot <- make_stage3_snapshot(state)
    state <- PolySTest:::missbayes_begin_run(state, snapshot)
    state <- PolySTest:::missbayes_accept_success(
        state,
        PolySTest:::run_missbayes_mock(snapshot)
    )
    result <- state$result

    state <- PolySTest:::missbayes_register_experiment(state)
    expect_identical(state$experiment_id, 2L)
    expect_identical(state$status, "idle")
    expect_identical(state$result, result)
    expect_true(state$stale)
    expect_null(state$snapshot)
})
