make_stage4_experiment <- function() {
    values <- matrix(
        c(
            10, 11, 12, 20, 21, 22,
            5, 6, 7, 8, 9, 10,
            NA, NA, NA, NA, NA, NA
        ),
        nrow = 3L,
        byrow = TRUE,
        dimnames = list(
            c("feature_1", "feature_2", "all_missing"),
            c("C1_1", "C1_2", "C1_3", "C2_1", "C2_2", "C2_3")
        )
    )
    sample_data <- S4Vectors::DataFrame(
        Condition = rep(c("C1", "C2"), each = 3L),
        Replicate = rep(seq_len(3L), times = 2L),
        row.names = colnames(values)
    )
    experiment <- SummarizedExperiment::SummarizedExperiment(
        assays = list(quant = values),
        colData = sample_data
    )
    S4Vectors::metadata(experiment) <- list(NumCond = 2L, NumReps = 3L)
    experiment
}

make_stage4_state <- function() {
    PolySTest:::missbayes_register_experiment(
        PolySTest:::new_missbayes_state()
    )
}

make_stage4_prepared_run <- function(state = make_stage4_state()) {
    PolySTest:::missbayes_prepare_run(
        state = state,
        experiment_input = make_stage4_experiment(),
        comparison_snapshot = list(reference = "C1", target = "C2"),
        paired = FALSE
    )
}

make_stage4_success <- function(snapshot, marker = "current") {
    list(
        status = "success",
        run_id = snapshot$run_id,
        experiment_id = snapshot$experiment_id,
        comparison = snapshot$comparison,
        table = data.frame(
            feature_id = snapshot$feature_ids,
            marker = marker,
            stringsAsFactors = FALSE
        )
    )
}

make_stage4_error <- function(snapshot, message = "worker failed") {
    list(
        status = "error",
        run_id = snapshot$run_id,
        experiment_id = snapshot$experiment_id,
        comparison = snapshot$comparison,
        error = message
    )
}

mock_stage4_adapter_result <- function() {
    list(
        raw = data.frame(
            HDI_Low = c(-1, -0.5),
            row.names = c("feature_1", "feature_2")
        ),
        results = data.frame(
            feature_id = c("feature_1", "feature_2", "all_missing"),
            fit_status = c("estimated", "estimated", "not_estimable"),
            stringsAsFactors = FALSE
        ),
        summary = list(
            directional_call_count = 1L,
            not_estimable_count = 1L
        )
    )
}

test_that("Stage 4 fixed settings and seed are explicit", {
    expect_identical(
        PolySTest:::missbayes_stage4_settings(),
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
    )
    expect_identical(PolySTest:::missbayes_stage4_seed(), 20260731L)
    expect_identical(PolySTest:::missbayes_stage5_default_alpha(), 0.05)
    expect_error(
        PolySTest:::validate_missbayes_task_settings(
            utils::modifyList(
                PolySTest:::missbayes_stage4_settings(),
                list(parallel = TRUE)
            )
        ),
        "parallel is fixed"
    )
    expect_identical(
        PolySTest:::validate_missbayes_task_settings(
            utils::modifyList(
                PolySTest:::missbayes_stage4_settings(),
                list(ROPE = c(-0.35, 0.35))
            )
        )$ROPE,
        c(-0.35, 0.35)
    )
})

test_that("worker payload contains only immutable ordinary R objects", {
    prepared <- make_stage4_prepared_run()
    payload <- prepared$payload

    expect_identical(
        names(payload),
        c("snapshot", "settings", "requested_seed", "alpha")
    )
    expect_true(PolySTest:::.missbayes_plain_object(payload))
    expect_false(isS4(payload$snapshot))
    expect_false(any(vapply(payload, is.function, logical(1))))
    expect_false(any(vapply(payload, is.environment, logical(1))))
    expect_silent(unserialize(serialize(payload, NULL, version = 3L)))
})

test_that("worker calls the adapter with exact settings and parallel FALSE", {
    prepared <- make_stage4_prepared_run()
    observed <- new.env(parent = emptyenv())

    testthat::local_mocked_bindings(
        prepare_missbayes_input = function(
            experiment_input,
            comparison_snapshot,
            paired,
            rope_half_width,
            alpha,
            seed,
            settings
        ) {
            observed$experiment_input <- experiment_input
            observed$comparison <- comparison_snapshot
            observed$paired <- paired
            observed$rope_half_width <- rope_half_width
            observed$alpha <- alpha
            observed$seed <- seed
            observed$settings <- settings
            structure(
                list(settings = settings),
                class = c("polystest_missbayes_input", "list")
            )
        },
        run_missbayes_model = function(prepared) {
            observed$model_parallel <- prepared$settings$parallel
            mock_stage4_adapter_result()
        },
        .package = "PolySTest"
    )

    envelope <- PolySTest:::run_missbayes_task(
        snapshot = prepared$payload$snapshot,
        settings = prepared$payload$settings,
        requested_seed = prepared$payload$requested_seed
    )

    expect_false(observed$paired)
    expect_identical(observed$rope_half_width, 0.2)
    expect_identical(observed$alpha, 0.05)
    expect_identical(observed$seed, 20260731L)
    expect_identical(
        observed$settings,
        PolySTest:::missbayes_default_settings()
    )
    expect_false(observed$model_parallel)
    expect_identical(envelope$settings, prepared$payload$settings)
    expect_identical(envelope$alpha, 0.05)
})

test_that("non-default ROPE and alpha reach the worker adapter", {
    settings <- PolySTest:::missbayes_stage4_settings()
    settings$ROPE <- c(-0.35, 0.35)
    prepared <- PolySTest:::missbayes_prepare_run(
        state = make_stage4_state(),
        experiment_input = make_stage4_experiment(),
        comparison_snapshot = list(reference = "C1", target = "C2"),
        paired = FALSE,
        settings = settings,
        alpha = 0.1
    )
    observed <- new.env(parent = emptyenv())

    testthat::local_mocked_bindings(
        prepare_missbayes_input = function(..., rope_half_width, alpha) {
            observed$rope_half_width <- rope_half_width
            observed$alpha <- alpha
            structure(
                list(settings = PolySTest:::missbayes_default_settings()),
                class = c("polystest_missbayes_input", "list")
            )
        },
        run_missbayes_model = function(prepared) mock_stage4_adapter_result(),
        .package = "PolySTest"
    )

    envelope <- PolySTest:::run_missbayes_task(
        snapshot = prepared$payload$snapshot,
        settings = prepared$payload$settings,
        alpha = prepared$payload$alpha,
        requested_seed = prepared$payload$requested_seed
    )

    expect_identical(observed$rope_half_width, 0.35)
    expect_identical(observed$alpha, 0.1)
    expect_identical(envelope$metadata$rope, c(-0.35, 0.35))
    expect_identical(envelope$metadata$rope_half_width, 0.35)
    expect_identical(envelope$metadata$alpha, 0.1)
})

test_that("task validation rejects invalid alpha and ROPE", {
    for (alpha in c(0, -0.01, 0.5, 0.75, Inf, NA_real_)) {
        expect_error(
            PolySTest:::validate_missbayes_task_alpha(alpha),
            "greater than 0 and less than 0.5"
        )
    }
    expect_identical(PolySTest:::validate_missbayes_task_alpha(0.1), 0.1)

    invalid_rope <- list(
        c(-0.2, 0.3), c(0, 0.2), c(-0.2, 0), c(0.2, -0.2),
        c(-Inf, Inf), c(-0.2), c("-0.2", "0.2")
    )
    for (rope in invalid_rope) {
        settings <- PolySTest:::missbayes_stage4_settings()
        settings$ROPE <- rope
        expect_error(
            PolySTest:::validate_missbayes_task_settings(settings),
            "symmetric around zero"
        )
    }
})

test_that("worker envelope carries identities, diagnostics and runtime metadata", {
    prepared <- make_stage4_prepared_run()
    testthat::local_mocked_bindings(
        prepare_missbayes_input = function(...) {
            structure(
                list(settings = PolySTest:::missbayes_default_settings()),
                class = c("polystest_missbayes_input", "list")
            )
        },
        run_missbayes_model = function(prepared) mock_stage4_adapter_result(),
        .package = "PolySTest"
    )

    envelope <- PolySTest:::run_missbayes_task(
        snapshot = prepared$payload$snapshot,
        settings = prepared$payload$settings,
        alpha = prepared$payload$alpha,
        requested_seed = prepared$payload$requested_seed
    )

    expect_identical(envelope$status, "success")
    expect_identical(envelope$run_id, prepared$payload$snapshot$run_id)
    expect_identical(
        envelope$experiment_id,
        prepared$payload$snapshot$experiment_id
    )
    expect_identical(envelope$comparison$name, "C2_vs_C1")
    expect_s3_class(envelope$table, "data.frame")
    expect_identical(envelope$adapter_summary$not_estimable_count, 1L)
    expect_identical(envelope$adapter_diagnostics$result_row_count, 3L)
    expect_identical(envelope$metadata$requested_seed, 20260731L)
    expect_identical(envelope$metadata$rope, c(-0.2, 0.2))
    expect_identical(envelope$metadata$alpha, 0.05)
    expect_identical(envelope$metadata$mcmc_settings$parallel, FALSE)
    expect_match(envelope$metadata$r_version, "R version")
    expect_true(is.numeric(envelope$runtime$elapsed_seconds))
    expect_identical(envelope$runtime$worker_pid, Sys.getpid())
    expect_match(envelope$metadata$reproducibility_scope, "not claimed")
})

test_that("successful task completion uses Stage 3 acceptance", {
    prepared <- make_stage4_prepared_run()
    accepted <- PolySTest:::missbayes_accept_task_outcome(
        prepared$state,
        make_stage4_success(prepared$payload$snapshot)
    )

    expect_identical(accepted$status, "success")
    expect_identical(accepted$result$table$marker, rep("current", 3L))
    expect_null(accepted$error)
    expect_false(accepted$stale)
})

test_that("failed rerun preserves a successful result and marks it stale", {
    first <- make_stage4_prepared_run()
    state <- PolySTest:::missbayes_accept_task_outcome(
        first$state,
        make_stage4_success(first$payload$snapshot, "previous")
    )
    previous <- state$result
    rerun <- make_stage4_prepared_run(state)
    failed <- PolySTest:::missbayes_accept_task_outcome(
        rerun$state,
        make_stage4_error(rerun$payload$snapshot, "clean failure")
    )

    expect_identical(failed$status, "error")
    expect_identical(failed$error, "clean failure")
    expect_identical(failed$result, previous)
    expect_true(failed$stale)
})

test_that("first-run task failure leaves result NULL", {
    prepared <- make_stage4_prepared_run()
    failed <- PolySTest:::missbayes_accept_task_outcome(
        prepared$state,
        make_stage4_error(prepared$payload$snapshot)
    )

    expect_identical(failed$status, "error")
    expect_null(failed$result)
    expect_false(failed$stale)
})

test_that("older run completion is ignored", {
    old <- make_stage4_prepared_run()
    current <- make_stage4_prepared_run(old$state)
    ignored <- PolySTest:::missbayes_accept_task_outcome(
        current$state,
        make_stage4_success(old$payload$snapshot, "old")
    )

    expect_identical(ignored, current$state)
    expect_identical(ignored$status, "running")
    expect_null(ignored$result)
})

test_that("completion from an old experiment is ignored", {
    old <- make_stage4_prepared_run()
    new_experiment_state <- PolySTest:::missbayes_register_experiment(old$state)
    current <- make_stage4_prepared_run(new_experiment_state)
    ignored <- PolySTest:::missbayes_accept_task_outcome(
        current$state,
        make_stage4_success(old$payload$snapshot, "old experiment")
    )

    expect_identical(ignored, current$state)
    expect_identical(ignored$experiment_id, 2L)
    expect_identical(ignored$status, "running")
})

test_that("paired invocation is rejected before task submission", {
    submitted <- FALSE
    submit <- function(payload) submitted <<- TRUE

    expect_error({
        prepared <- PolySTest:::missbayes_prepare_run(
            state = make_stage4_state(),
            experiment_input = make_stage4_experiment(),
            comparison_snapshot = list(reference = "C1", target = "C2"),
            paired = TRUE
        )
        submit(prepared$payload)
    }, "does not support paired")
    expect_false(submitted)
})

test_that("malformed comparison snapshot is rejected before submission", {
    submitted <- FALSE
    submit <- function(payload) submitted <<- TRUE

    expect_error({
        prepared <- PolySTest:::missbayes_prepare_run(
            state = make_stage4_state(),
            experiment_input = make_stage4_experiment(),
            comparison_snapshot = rbind(
                c("C1", "C2"),
                c("C2", "C1")
            ),
            paired = FALSE
        )
        submit(prepared$payload)
    }, "exactly one pair")
    expect_false(submitted)
})

test_that("worker errors become clean server error state", {
    prepared <- make_stage4_prepared_run()
    testthat::local_mocked_bindings(
        prepare_missbayes_input = function(...) {
            structure(
                list(settings = PolySTest:::missbayes_default_settings()),
                class = c("polystest_missbayes_input", "list")
            )
        },
        run_missbayes_model = function(prepared) {
            stop("worker\nmodel   failed")
        },
        .package = "PolySTest"
    )

    outcome <- PolySTest:::run_missbayes_task_outcome(
        snapshot = prepared$payload$snapshot,
        settings = prepared$payload$settings,
        alpha = prepared$payload$alpha,
        requested_seed = prepared$payload$requested_seed
    )
    failed <- PolySTest:::missbayes_accept_task_outcome(
        prepared$state,
        outcome
    )

    expect_identical(outcome$status, "error")
    expect_identical(outcome$run_id, prepared$state$run_id)
    expect_identical(outcome$experiment_id, prepared$state$experiment_id)
    expect_identical(failed$status, "error")
    expect_identical(failed$error, "worker model failed")
    expect_null(failed$result)
})

test_that("worker count override validates and falls back safely", {
    expect_identical(PolySTest:::missbayes_worker_count(""), 1L)
    expect_identical(PolySTest:::missbayes_worker_count("0"), 1L)
    expect_identical(PolySTest:::missbayes_worker_count("-2"), 1L)
    expect_identical(PolySTest:::missbayes_worker_count("two"), 1L)
    expect_identical(PolySTest:::missbayes_worker_count("2.5"), 1L)
    expect_identical(PolySTest:::missbayes_worker_count(" 3 "), 3L)
})

test_that("task settings reject mutation and malformed plain snapshots", {
    prepared <- make_stage4_prepared_run()
    malformed <- prepared$payload$snapshot
    malformed$condition_labels[[1L]] <- "wrong"
    expect_error(
        PolySTest:::create_missbayes_task_payload(malformed),
        "inconsistent fields"
    )

    non_plain <- prepared$payload$snapshot
    non_plain$experiment_metadata$reactive_state <- new.env()
    expect_error(
        PolySTest:::create_missbayes_task_payload(non_plain),
        "ordinary R objects only"
    )
})
