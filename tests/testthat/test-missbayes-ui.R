make_stage5_experiment <- function() {
    values <- matrix(
        seq_len(36),
        nrow = 6L,
        dimnames = list(
            paste0("feature_", seq_len(6L)),
            c("A_1", "A_2", "A_3", "B_1", "B_2", "B_3")
        )
    )
    values[6L, ] <- NA_real_
    sample_data <- S4Vectors::DataFrame(
        Condition = rep(c("A", "B"), each = 3L),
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

make_stage5_raw <- function() {
    data.frame(
        HDI_Low = c(0.2, -1.5, -0.1, -0.5, NA),
        HDI_High = c(1.5, -0.2, 0.1, 0.5, NA),
        Median = c(0.8, -0.9, 0, 0.1, NA),
        pLtCompVal = c(0.05, 0.04, 0.49, 0.45, NA),
        pLtROPE = c(2, 95, 3, 4, NA),
        pInROPE = c(3, 3, 95, 4, NA),
        pGtROPE = c(95, 2, 2, 92, NA),
        ESS = c(1000, 900, 800, 700, NA),
        MCSE = c(0.01, 0.02, 0.01, 0.03, NA),
        max_rhat = c(1.01, 1.02, 1, 1.05, NA),
        Convergence = c("Good", "Moderate", "Good", "Poor", NA),
        row.names = paste0("feature_", seq_len(5L)),
        stringsAsFactors = FALSE
    )
}

make_stage5_adapter_result <- function(rope_half_width = 0.3, alpha = 0.05) {
    prepared <- PolySTest:::prepare_missbayes_input(
        make_stage5_experiment(),
        list(reference = "A", target = "B"),
        paired = FALSE,
        rope_half_width = rope_half_width,
        alpha = alpha,
        seed = 20260731L
    )
    PolySTest:::normalize_missbayes_output(make_stage5_raw(), prepared)
}

make_stage5_envelope <- function(run_id = 1L, experiment_id = 1L,
                                 rope_half_width = 0.3, alpha = 0.05) {
    adapter <- make_stage5_adapter_result(rope_half_width, alpha)
    settings <- PolySTest:::missbayes_stage4_settings()
    settings$ROPE <- c(-rope_half_width, rope_half_width)
    list(
        status = "success",
        run_id = run_id,
        experiment_id = experiment_id,
        comparison = list(reference = "A", target = "B", name = "B_vs_A"),
        table = adapter$results,
        adapter_summary = adapter$summary,
        settings = settings,
        alpha = alpha,
        metadata = list(
            requested_seed = 20260731L,
            rope = settings$ROPE,
            rope_half_width = rope_half_width,
            alpha = alpha,
            missbayes_package_version = "0.0.0-test",
            r_version = R.version.string,
            jags_version = "4.3.2"
        ),
        runtime = list(elapsed_seconds = 12.5)
    )
}

make_stage5_running <- function(rope_half_width = 0.3, alpha = 0.1) {
    state <- PolySTest:::missbayes_register_experiment(
        PolySTest:::new_missbayes_state()
    )
    PolySTest:::prepare_missbayes_stage5_run(
        state = state,
        experiment_input = make_stage5_experiment(),
        all_comparisons = matrix(c("A", "B"), nrow = 1L),
        selection = "comparison_1",
        paired = FALSE,
        rope_half_width = rope_half_width,
        alpha = alpha
    )
}

test_that("comparison selector preserves target_vs_reference orientation", {
    comparisons <- rbind(c("A", "B"), c("A", "C"))
    choices <- PolySTest:::missbayes_comparison_choices(comparisons)

    expect_identical(choices$value, c("comparison_1", "comparison_2"))
    expect_identical(choices$label, c("B_vs_A", "C_vs_A"))
    expect_identical(
        PolySTest:::missbayes_resolve_comparison(
            comparisons,
            "comparison_2"
        ),
        list(reference = "A", target = "C", name = "C_vs_A")
    )
    expect_error(
        PolySTest:::missbayes_resolve_comparison(comparisons, "comparison_3"),
        "no longer available"
    )
    expect_equal(
        nrow(PolySTest:::missbayes_comparison_choices(NULL)),
        0L
    )
})

test_that("Stage 5 control validation blocks invalid and paired runs", {
    state <- PolySTest:::missbayes_register_experiment(
        PolySTest:::new_missbayes_state()
    )
    arguments <- list(
        state = state,
        experiment_input = make_stage5_experiment(),
        all_comparisons = matrix(c("A", "B"), nrow = 1L),
        selection = "comparison_1",
        paired = FALSE,
        rope_half_width = 0.2,
        alpha = 0.05
    )

    expect_error(
        do.call(
            PolySTest:::prepare_missbayes_stage5_run,
            utils::modifyList(arguments, list(paired = TRUE))
        ),
        "does not support paired"
    )
    for (rope in c(0, -0.2, Inf, NA_real_)) {
        expect_error(
            do.call(
                PolySTest:::prepare_missbayes_stage5_run,
                utils::modifyList(arguments, list(rope_half_width = rope))
            ),
            "positive finite"
        )
    }
    for (alpha in c(0, -0.01, 0.5, 0.75, Inf, NA_real_)) {
        expect_error(
            do.call(
                PolySTest:::prepare_missbayes_stage5_run,
                utils::modifyList(arguments, list(alpha = alpha))
            ),
            "greater than 0 and less than 0.5"
        )
    }
})

test_that("valid Stage 5 controls reach the Stage 4 immutable invocation path", {
    experiment <- make_stage5_experiment()
    currse <- experiment
    FullReg <- data.frame(existing_polystest_result = seq_len(3L))
    before <- list(currse = currse, FullReg = FullReg)
    state <- PolySTest:::missbayes_register_experiment(
        PolySTest:::new_missbayes_state()
    )

    prepared <- PolySTest:::prepare_missbayes_stage5_run(
        state = state,
        experiment_input = experiment,
        all_comparisons = matrix(c("A", "B"), nrow = 1L),
        selection = "comparison_1",
        paired = FALSE,
        rope_half_width = 0.3,
        alpha = 0.1
    )

    expect_s3_class(prepared$payload, "polystest_missbayes_task_payload")
    expect_identical(prepared$payload$snapshot$comparison$name, "B_vs_A")
    expect_identical(prepared$payload$settings$ROPE, c(-0.3, 0.3))
    expect_identical(prepared$payload$alpha, 0.1)
    expect_identical(prepared$state$status, "running")
    expect_identical(currse, before$currse)
    expect_identical(FullReg, before$FullReg)
})

test_that("status views cover idle running success and first-run error", {
    idle <- PolySTest:::missbayes_status_view(
        PolySTest:::new_missbayes_state()
    )
    expect_identical(idle$status, "idle")
    expect_match(idle$headline, "not yet been run")
    expect_false(idle$has_result)

    running <- make_stage5_running()
    running_view <- PolySTest:::missbayes_status_view(
        running$state,
        running$payload
    )
    expect_identical(running_view$status, "running")
    expect_match(running_view$message, "background")
    expect_false(grepl("%", running_view$message, fixed = TRUE))
    expect_identical(running_view$parameters$comparison$name, "B_vs_A")
    expect_identical(running_view$parameters$rope, c(-0.3, 0.3))
    expect_identical(running_view$parameters$alpha, 0.1)

    success_state <- PolySTest:::missbayes_accept_success(
        running$state,
        make_stage5_envelope(
            run_id = running$state$run_id,
            experiment_id = running$state$experiment_id,
            rope_half_width = 0.3,
            alpha = 0.1
        )
    )
    success <- PolySTest:::missbayes_status_view(success_state)
    expect_identical(success$status, "success")
    expect_false(success$stale)
    expect_identical(success$summary$estimated_count, 4L)
    expect_identical(success$summary$fit_failed_count, 1L)
    expect_identical(success$summary$not_estimable_count, 1L)

    first <- make_stage5_running()
    failed_state <- PolySTest:::missbayes_accept_error(
        first$state,
        first$state$run_id,
        first$state$experiment_id,
        "first run failed"
    )
    failed <- PolySTest:::missbayes_status_view(failed_state)
    expect_identical(failed$status, "error")
    expect_match(failed$message, "first run failed")
    expect_false(failed$has_result)
    expect_false(failed$stale)
})

test_that("failed reruns and new experiments expose retained results as stale", {
    first <- make_stage5_running(rope_half_width = 0.3, alpha = 0.1)
    success <- PolySTest:::missbayes_accept_success(
        first$state,
        make_stage5_envelope(
            run_id = first$state$run_id,
            experiment_id = first$state$experiment_id,
            rope_half_width = 0.3,
            alpha = 0.1
        )
    )
    rerun <- PolySTest:::prepare_missbayes_stage5_run(
        state = success,
        experiment_input = make_stage5_experiment(),
        all_comparisons = matrix(c("A", "B"), nrow = 1L),
        selection = "comparison_1",
        paired = FALSE,
        rope_half_width = 0.4,
        alpha = 0.2
    )
    running_view <- PolySTest:::missbayes_status_view(rerun$state, rerun$payload)
    expect_true(running_view$stale)
    expect_identical(running_view$parameters$rope, c(-0.4, 0.4))

    failed_state <- PolySTest:::missbayes_accept_error(
        rerun$state,
        rerun$state$run_id,
        rerun$state$experiment_id,
        "rerun failed"
    )
    failed <- PolySTest:::missbayes_status_view(failed_state)
    expect_true(failed$stale)
    expect_true(failed$has_result)
    expect_identical(failed$parameters$rope, c(-0.3, 0.3))
    expect_identical(failed$parameters$alpha, 0.1)

    new_experiment <- PolySTest:::missbayes_register_experiment(success)
    stale <- PolySTest:::missbayes_status_view(new_experiment)
    expect_identical(stale$status, "idle")
    expect_true(stale$stale)
    expect_match(stale$headline, "current experiment")
    expect_identical(stale$parameters$rope, c(-0.3, 0.3))
})

test_that("inclusive classification and directional errors retain adapter semantics", {
    result <- make_stage5_adapter_result(alpha = 0.05)$results

    expect_identical(
        result$decision,
        c(
            "up", "down", "practically_unchanged", "uncertain",
            NA_character_, NA_character_
        )
    )
    expect_equal(result$posterior_error_probability[1:3], c(0.05, 0.05, 0.05))
    expect_equal(result$directional_local_fdr[1:2], c(0.05, 0.05))
    expect_true(all(is.na(result$directional_local_fdr[3:6])))
    expect_true(all(is.na(result$decision[5:6])))
    expect_identical(
        result$fit_status,
        c(rep("estimated", 4L), "fit_failed", "not_estimable")
    )
})

test_that("results table retains all features, order and normalized probabilities", {
    envelope <- make_stage5_envelope()
    table <- PolySTest:::missbayes_display_table(envelope)

    expect_equal(nrow(table), 6L)
    expect_identical(table[["Feature ID"]], paste0("feature_", seq_len(6L)))
    expect_identical(
        table[["Fit status"]][5:6],
        c("fit_failed", "not_estimable")
    )
    probability_columns <- grep("^Probability", names(table), value = TRUE)
    expect_true(all(vapply(
        table[probability_columns],
        function(x) all(is.na(x) | (x >= 0 & x <= 1)),
        logical(1)
    )))
    expect_true("Bayesian directional local FDR" %in% names(table))
    expect_false(any(c("p_value", "q_value", "FDR") %in% names(table)))
})

test_that("CSV exports all rows with per-result metadata and fixed settings", {
    envelope <- make_stage5_envelope(rope_half_width = 0.3, alpha = 0.1)
    csv <- PolySTest:::missbayes_csv_export(envelope)

    expect_equal(nrow(csv), 6L)
    expect_identical(csv$feature_id, paste0("feature_", seq_len(6L)))
    expect_true(all(csv$comparison_identity == "B_vs_A"))
    expect_true(all(csv$rope_lower == -0.3))
    expect_true(all(csv$rope_upper == 0.3))
    expect_true(all(csv$posterior_error_cutoff_alpha == 0.1))
    expect_true(all(csv$run_id == 1L))
    expect_true(all(csv$experiment_id == 1L))
    expect_true(all(csv$seed == 20260731L))
    expect_true(all(csv$threshold == 0))
    expect_true(all(csv$n_adapt == 1000L))
    expect_true(all(csv$worker_missbayes_parallel == FALSE))
    expect_true("bayesian_directional_local_fdr" %in% names(csv))
    expect_false(any(c("p_value", "q_value", "FDR") %in% names(csv)))
    expect_match(
        PolySTest:::missbayes_csv_filename(
            envelope,
            as.POSIXct("2026-08-03 12:34:56", tz = "UTC")
        ),
        "^MissBayes_B_vs_A_20260803-123456\\.csv$"
    )
})
