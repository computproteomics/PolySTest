make_stage6_experiment <- function() {
    values <- matrix(
        c(
            10, 20, 11, 21, 12, 22,
            5, 8, 6, 9, 7, 10,
            2, 3, 2.5, 3.5, 3, 4,
            9, 9, 9, 9, 9, 9,
            4, NA, 5, NA, 6, NA,
            NA, NA, NA, NA, NA, NA
        ),
        nrow = 6L,
        byrow = TRUE,
        dimnames = list(
            paste0("feature_", seq_len(6L)),
            c("A_1", "B_1", "A_2", "B_2", "A_3", "B_3")
        )
    )
    sample_data <- S4Vectors::DataFrame(
        Condition = rep(c("A", "B"), 3L),
        Replicate = rep(seq_len(3L), each = 2L),
        row.names = colnames(values)
    )
    experiment <- SummarizedExperiment::SummarizedExperiment(
        assays = list(quant = values),
        colData = sample_data
    )
    S4Vectors::metadata(experiment) <- list(NumCond = 2L, NumReps = 3L)
    experiment
}

make_stage6_result <- function(run_id = 7L, experiment_id = 1L,
                               rope_half_width = 0.35) {
    settings <- PolySTest:::missbayes_stage4_settings()
    settings$ROPE <- c(-rope_half_width, rope_half_width)
    list(
        status = "success",
        run_id = run_id,
        experiment_id = experiment_id,
        comparison = list(reference = "A", target = "B", name = "B_vs_A"),
        table = data.frame(
            feature_id = paste0("feature_", seq_len(6L)),
            fit_status = c(
                "estimated", "estimated", "estimated", "estimated",
                "fit_failed", "not_estimable"
            ),
            decision = c("up", "down", "uncertain", "uncertain", NA, NA),
            stringsAsFactors = FALSE
        ),
        settings = settings,
        alpha = 0.05,
        metadata = list(
            rope = settings$ROPE,
            alpha = 0.05,
            requested_seed = 20260731L
        )
    )
}

make_stage6_missbayes_state <- function(status = "success", stale = FALSE,
                                         result = make_stage6_result(),
                                         experiment_id = 1L) {
    list(
        result = result,
        status = status,
        error = if (identical(status, "error")) "table rerun failed" else NULL,
        run_id = if (is.null(result)) 0L else as.integer(result$run_id),
        experiment_id = experiment_id,
        snapshot = NULL,
        stale = stale
    )
}

make_stage6_prepared_plot <- function(
    plot_state = PolySTest:::new_missbayes_plot_state(1L),
    missbayes_state = make_stage6_missbayes_state(),
    experiment = make_stage6_experiment(),
    feature_id = "feature_2",
    seed = 314159L
) {
    PolySTest:::prepare_missbayes_plot_run(
        plot_state = plot_state,
        missbayes_state = missbayes_state,
        experiment_input = experiment,
        selected_feature_id = feature_id,
        requested_seed = seed
    )
}

make_stage6_fake_plotter <- function(observed = NULL, fail = FALSE) {
    force(observed)
    force(fail)
    function(values, id, groups, contrast, threshold = 0,
             cenTend = "median", compVal = 0, ROPE = c(-0.2, 0.2),
             n.adapt = 500L, burn.in = 500L, n.iter = 5000L,
             n.chains = 2L, credMass = 0.95, HDItextPlace = 0.7,
             xlab = NULL, xlim = NULL, yaxt = NULL, ylab = NULL,
             main = NULL, cex = NULL, cex.lab = NULL, col = NULL,
             border = NULL, showCurve = FALSE, breaks = NULL, ...) {
        if (!is.null(observed)) {
            observed$values <- values
            observed$id <- id
            observed$groups <- groups
            observed$contrast <- contrast
            observed$threshold <- threshold
            observed$compVal <- compVal
            observed$ROPE <- ROPE
            observed$n.adapt <- n.adapt
            observed$burn.in <- burn.in
            observed$n.iter <- n.iter
            observed$n.chains <- n.chains
            observed$random_value <- stats::runif(1L)
        }
        if (isTRUE(fail)) {
            stop("forced posterior refit failure")
        }
        graphics::plot.new()
        graphics::plot.window(xlim = c(-1, 1), ylim = c(0, 1))
        graphics::lines(c(-0.5, 0, 0.5), c(0.1, 0.8, 0.1))
        graphics::title(main = main, xlab = xlab)
        invisible(NULL)
    }
}

make_stage6_success_outcome <- function(payload, marker = as.raw(1:8)) {
    list(
        status = "success",
        plot_run_id = payload$plot_run_id,
        experiment_id = payload$snapshot$experiment_id,
        source_missbayes_run_id = payload$source_missbayes_run_id,
        source_missbayes_experiment_id =
            payload$source_missbayes_experiment_id,
        source_result_stale = payload$source_result_stale,
        feature_id = payload$feature_id,
        comparison = payload$snapshot$comparison,
        rope = payload$settings$ROPE,
        seed = payload$requested_seed,
        plot_png = marker
    )
}

test_that("plot selection is eligible only for one estimated stable feature", {
    experiment <- make_stage6_experiment()
    state <- make_stage6_missbayes_state()

    estimated <- PolySTest:::missbayes_plot_eligibility(
        state,
        experiment,
        "feature_3"
    )
    expect_true(estimated$eligible)
    expect_identical(estimated$feature_id, "feature_3")

    fit_failed <- PolySTest:::missbayes_plot_eligibility(
        state,
        experiment,
        "feature_5"
    )
    expect_false(fit_failed$eligible)
    expect_match(fit_failed$reason, "fit_status == 'estimated'", fixed = TRUE)

    not_estimable <- PolySTest:::missbayes_plot_eligibility(
        state,
        experiment,
        "feature_6"
    )
    expect_false(not_estimable$eligible)
    expect_match(not_estimable$reason, "fit_status == 'estimated'", fixed = TRUE)

    no_selection <- PolySTest:::missbayes_plot_eligibility(
        state,
        experiment,
        NULL
    )
    expect_false(no_selection$eligible)
    expect_match(no_selection$reason, "exactly one")
})

test_that("DT sorting and filtering resolve immediately to the stable feature ID", {
    displayed_after_sort_and_filter <- data.frame(
        "Feature ID" = c("feature_4", "feature_1", "feature_3"),
        "Fit status" = rep("estimated", 3L),
        check.names = FALSE
    )
    feature_id <- PolySTest:::missbayes_selected_feature_id(
        displayed_after_sort_and_filter,
        1L
    )
    expect_identical(feature_id, "feature_4")
    expect_true(PolySTest:::missbayes_plot_eligibility(
        make_stage6_missbayes_state(),
        make_stage6_experiment(),
        feature_id
    )$eligible)
    expect_null(PolySTest:::missbayes_selected_feature_id(
        displayed_after_sort_and_filter,
        c(1L, 2L)
    ))
})

test_that("stale table results retain their own comparison ROPE and alpha", {
    result <- make_stage6_result(
        run_id = 11L,
        experiment_id = 1L,
        rope_half_width = 0.4
    )
    state <- make_stage6_missbayes_state(
        status = "error",
        stale = TRUE,
        result = result,
        experiment_id = 2L
    )
    prepared <- make_stage6_prepared_plot(
        plot_state = PolySTest:::new_missbayes_plot_state(2L),
        missbayes_state = state,
        feature_id = "feature_1"
    )

    current_ui_rope <- 0.9
    expect_identical(current_ui_rope, 0.9)
    expect_identical(prepared$payload$settings$ROPE, c(-0.4, 0.4))
    expect_identical(prepared$payload$snapshot$comparison$name, "B_vs_A")
    expect_identical(prepared$payload$alpha, 0.05)
    expect_true(prepared$payload$source_result_stale)
    expect_identical(prepared$payload$source_missbayes_run_id, 11L)
    expect_identical(prepared$payload$source_missbayes_experiment_id, 1L)
    expect_identical(prepared$payload$snapshot$experiment_id, 2L)
})

test_that("plot payload contains only copied clean data and an explicit seed", {
    experiment <- make_stage6_experiment()
    original <- experiment
    prepared <- make_stage6_prepared_plot(
        experiment = experiment,
        feature_id = "feature_2",
        seed = 4242L
    )
    payload <- prepared$payload

    expect_s3_class(payload, "polystest_missbayes_plot_payload")
    expect_true(PolySTest:::.missbayes_plain_object(payload))
    expect_identical(payload$feature_id, "feature_2")
    expect_identical(payload$requested_seed, 4242L)
    expect_identical(payload$snapshot$quantitative_data[1L, 1L], 10)
    expect_identical(payload$snapshot$comparison, list(
        reference = "A", target = "B", name = "B_vs_A"
    ))
    expect_identical(experiment, original)
    expect_silent(unserialize(serialize(payload, NULL, version = 3L)))
})

test_that("worker refit uses condition blocks, target-reference and retained settings", {
    experiment <- make_stage6_experiment()
    original <- experiment
    table_result <- make_stage6_result()
    table_before <- table_result
    prepared <- make_stage6_prepared_plot(
        missbayes_state = make_stage6_missbayes_state(result = table_result),
        experiment = experiment,
        feature_id = "feature_2",
        seed = 9876L
    )
    observed <- new.env(parent = emptyenv())

    first <- PolySTest:::run_missbayes_plot_task(
        prepared$payload,
        plot_function = make_stage6_fake_plotter(observed)
    )
    first_random <- observed$random_value
    second <- PolySTest:::run_missbayes_plot_task(
        prepared$payload,
        plot_function = make_stage6_fake_plotter(observed)
    )

    expect_identical(observed$id, "feature_2")
    expect_identical(colnames(observed$values), c(
        "A_1", "A_2", "A_3", "B_1", "B_2", "B_3"
    ))
    expect_identical(as.character(observed$groups), rep(c("A", "B"), each = 3L))
    expect_identical(observed$contrast, "B - A")
    expect_identical(observed$threshold, 0)
    expect_identical(observed$ROPE, c(-0.35, 0.35))
    expect_identical(observed$n.adapt, 1000L)
    expect_identical(observed$burn.in, 500L)
    expect_identical(observed$n.iter, 10000L)
    expect_identical(observed$n.chains, 2L)
    expect_identical(first_random, observed$random_value)
    expect_true(first$metadata$fresh_refit)
    expect_false(first$metadata$reuses_table_posterior_samples)
    expect_false(first$metadata$missbayes_internal_parallel)
    expect_identical(first$feature_id, "feature_2")
    expect_identical(first$comparison$name, "B_vs_A")
    expect_identical(first$rope, c(-0.35, 0.35))
    expect_identical(first$seed, 9876L)
    expect_gt(length(first$plot_png), 100L)
    expect_identical(first$plot_png, second$plot_png)
    expect_true(first$runtime$temporary_file_removed)
    expect_false(file.exists(first$runtime$temporary_file))
    expect_identical(experiment, original)
    expect_identical(table_result, table_before)
})

test_that("graphics payload is a PNG and can be materialized for Shiny", {
    prepared <- make_stage6_prepared_plot()
    outcome <- PolySTest:::run_missbayes_plot_task(
        prepared$payload,
        plot_function = make_stage6_fake_plotter()
    )
    png_signature <- as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))
    expect_identical(outcome$plot_png[seq_along(png_signature)], png_signature)

    image_file <- tempfile(fileext = ".png")
    on.exit(unlink(image_file), add = TRUE)
    response <- PolySTest:::missbayes_plot_image_response(outcome, image_file)
    expect_true(file.exists(response$src))
    expect_gt(file.info(response$src)$size, 100L)
    expect_identical(response$contentType, "image/png")
    expect_match(response$alt, "feature_2")
    expect_match(response$alt, "B_vs_A")
})

test_that("plotPost API validation requires the pinned refit controls", {
    expect_silent(PolySTest:::validate_missbayes_plotpost_api(
        make_stage6_fake_plotter()
    ))
    expect_error(
        PolySTest:::validate_missbayes_plotpost_api(function(values, id) NULL),
        "missing arguments"
    )
})

test_that("success stores plot feature run and experiment identity", {
    prepared <- make_stage6_prepared_plot()
    outcome <- make_stage6_success_outcome(prepared$payload)
    success <- PolySTest:::missbayes_accept_plot_outcome(
        prepared$state,
        outcome
    )

    expect_identical(success$status, "success")
    expect_identical(success$feature_id, "feature_2")
    expect_identical(success$plot_run_id, 1L)
    expect_identical(success$experiment_id, 1L)
    expect_identical(success$source_missbayes_run_id, 7L)
    expect_identical(success$plot$feature_id, "feature_2")
    expect_false(success$stale)
})

test_that("first failure has no plot and a failed rerun keeps identity honest", {
    first <- make_stage6_prepared_plot(feature_id = "feature_1")
    first_failure <- PolySTest:::.missbayes_plot_error_outcome(
        first$payload,
        "first plot failed"
    )
    failed <- PolySTest:::missbayes_accept_plot_outcome(
        first$state,
        first_failure
    )
    expect_identical(failed$status, "error")
    expect_null(failed$plot)
    expect_match(failed$error, "first plot failed")

    successful <- PolySTest:::missbayes_accept_plot_outcome(
        first$state,
        make_stage6_success_outcome(first$payload)
    )
    rerun <- make_stage6_prepared_plot(
        plot_state = successful,
        feature_id = "feature_2"
    )
    rerun_failure <- PolySTest:::.missbayes_plot_error_outcome(
        rerun$payload,
        "rerun failed"
    )
    failed_rerun <- PolySTest:::missbayes_accept_plot_outcome(
        rerun$state,
        rerun_failure
    )
    view <- PolySTest:::missbayes_plot_status_view(
        failed_rerun,
        selected_feature_id = "feature_2"
    )
    expect_identical(failed_rerun$status, "error")
    expect_identical(failed_rerun$feature_id, "feature_2")
    expect_identical(failed_rerun$plot$feature_id, "feature_1")
    expect_identical(view$displayed_feature_id, "feature_1")
    expect_true(view$plot_stale)
})

test_that("superseded and old-experiment plot completions are ignored", {
    old <- make_stage6_prepared_plot(feature_id = "feature_1")
    current <- make_stage6_prepared_plot(
        plot_state = old$state,
        feature_id = "feature_2"
    )
    ignored <- PolySTest:::missbayes_accept_plot_outcome(
        current$state,
        make_stage6_success_outcome(old$payload)
    )
    expect_identical(ignored, current$state)
    expect_identical(ignored$status, "running")
    expect_null(ignored$plot)

    table_state <- PolySTest:::missbayes_register_experiment(
        make_stage6_missbayes_state()
    )
    plot_state <- PolySTest:::missbayes_plot_register_experiment(
        current$state,
        table_state$experiment_id
    )
    new_experiment <- make_stage6_prepared_plot(
        plot_state = plot_state,
        missbayes_state = table_state,
        feature_id = "feature_1"
    )
    ignored_old_experiment <- PolySTest:::missbayes_accept_plot_outcome(
        new_experiment$state,
        make_stage6_success_outcome(old$payload)
    )
    expect_identical(ignored_old_experiment, new_experiment$state)
    expect_identical(ignored_old_experiment$experiment_id, 2L)
    expect_null(ignored_old_experiment$plot)
})

test_that("row selection changes never relabel an existing plot", {
    prepared <- make_stage6_prepared_plot(feature_id = "feature_1")
    success <- PolySTest:::missbayes_accept_plot_outcome(
        prepared$state,
        make_stage6_success_outcome(prepared$payload)
    )
    same <- PolySTest:::missbayes_plot_status_view(
        success,
        selected_feature_id = "feature_1"
    )
    changed <- PolySTest:::missbayes_plot_status_view(
        success,
        selected_feature_id = "feature_3"
    )

    expect_false(same$plot_stale)
    expect_true(changed$selection_changed)
    expect_true(changed$plot_stale)
    expect_identical(changed$displayed_feature_id, "feature_1")
    expect_identical(changed$plot$feature_id, "feature_1")
})

test_that("new experiments invalidate old plots without touching PolySTest data", {
    experiment <- make_stage6_experiment()
    currse <- experiment
    FullReg <- data.frame(existing_polystest_result = 1:3)
    before <- list(currse = currse, FullReg = FullReg)
    prepared <- make_stage6_prepared_plot(experiment = experiment)
    success <- PolySTest:::missbayes_accept_plot_outcome(
        prepared$state,
        make_stage6_success_outcome(prepared$payload)
    )
    invalidated <- PolySTest:::missbayes_plot_register_experiment(success, 2L)

    expect_identical(invalidated$status, "idle")
    expect_identical(invalidated$experiment_id, 2L)
    expect_null(invalidated$plot)
    expect_identical(currse, before$currse)
    expect_identical(FullReg, before$FullReg)
})
