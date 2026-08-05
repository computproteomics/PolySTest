make_missbayes_experiment <- function() {
    values <- matrix(
        c(
            10, 11, 12, 13, 14, 15,
            20, NaN, 22, 23, 24, 25,
            30, 31, Inf, 33, 34, 35,
            40, 41, 42, 43, 44, 45,
            50, 51, 52, 53, 54, 55,
            NA, NaN, Inf, -Inf, NA, NA
        ),
        nrow = 6,
        byrow = TRUE,
        dimnames = list(
            paste0("feature_", 1:6),
            c("A_1", "B_1", "A_2", "B_2", "A_3", "B_3")
        )
    )
    sample_data <- data.frame(
        Condition = rep(c("A", "B"), 3),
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

make_missbayes_raw <- function() {
    data.frame(
        HDI_Low = c(0.4, -1.3, -0.1, -0.8, NA),
        HDI_High = c(1.4, -0.3, 0.1, 0.9, NA),
        Median = c(0.9, -0.8, 0, 0.1, NA),
        pLtCompVal = c(0.01, 0.02, 0.45, 0.4, NA),
        pLtROPE = c(2, 96, 2, 30, NA),
        pInROPE = c(3, 2, 95, 40, NA),
        pGtROPE = c(95, 2, 3, 30, NA),
        ESS = c(1200, 1100, 900, 150, NA),
        MCSE = c(0.01, 0.02, 0.01, 0.1, NA),
        max_rhat = c(1.001, 1.005, 1.02, 1.2, NA),
        Convergence = c("Strong", "Strong", "Moderate", "Poor", NA),
        row.names = paste0("feature_", 1:5)
    )
}

test_that("initial MissBayes settings are fixed and validated", {
    settings <- PolySTest:::missbayes_default_settings()
    expect_identical(settings$threshold, 0)
    expect_identical(settings$parallel, FALSE)
    expect_identical(settings$n.adapt, 1000L)
    expect_identical(settings$burn.in, 500L)
    expect_identical(settings$n.iter, 10000L)
    expect_identical(settings$n.chains, 2L)
    expect_identical(settings$mcmcDiag, TRUE)

    expect_error(
        PolySTest:::validate_missbayes_settings(list(parallel = TRUE)),
        "parallel processing must be FALSE"
    )
    expect_error(
        PolySTest:::validate_missbayes_settings(list(n.chains = 3L)),
        "fixed at 2"
    )
})

test_that("comparison snapshots are pure, single and directional", {
    snapshot <- list(reference = "A", target = "B")
    original <- snapshot
    result <- PolySTest:::validate_missbayes_comparison_snapshot(
        snapshot,
        c("A", "B", "C")
    )
    expect_identical(result, list(
        reference = "A",
        target = "B",
        name = "B_vs_A"
    ))
    expect_identical(snapshot, original)
    expect_error(
        PolySTest:::validate_missbayes_comparison_snapshot(
            matrix(c("A", "B", "A", "C"), nrow = 2, byrow = TRUE),
            c("A", "B", "C")
        ),
        "exactly one pair"
    )
    expect_error(
        PolySTest:::validate_missbayes_comparison_snapshot(
            list(reference = "A", target = "missing"),
            c("A", "B")
        ),
        "unknown conditions"
    )
})

test_that("paired designs are blocked rather than downgraded", {
    expect_error(
        PolySTest:::prepare_missbayes_input(
            make_missbayes_experiment(),
            list(reference = "A", target = "B"),
            paired = TRUE
        ),
        "does not support paired or blocked designs"
    )
})

test_that("preparation copies, cleans and condition-orders the assay", {
    experiment <- make_missbayes_experiment()
    experiment_before <- experiment
    assay_before <- SummarizedExperiment::assay(experiment, "quant")

    prepared <- PolySTest:::prepare_missbayes_input(
        experiment,
        list(reference = "A", target = "B"),
        paired = FALSE,
        rope_half_width = 0.25,
        alpha = 0.05,
        seed = 42L
    )

    expect_identical(
        prepared$sample_names,
        c("A_1", "A_2", "A_3", "B_1", "B_2", "B_3")
    )
    expect_identical(
        prepared$sample_names,
        prepared$original_sample_names[prepared$sample_order]
    )
    expect_identical(as.character(prepared$groups), rep(c("A", "B"), each = 3))
    expect_true(all(is.na(prepared$values[!is.finite(prepared$values)])))
    expect_false(any(is.infinite(prepared$values), na.rm = TRUE))
    expect_identical(prepared$all_missing_feature_ids, "feature_6")
    expect_false("feature_6" %in% rownames(prepared$values))
    expect_identical(prepared$rope, c(-0.25, 0.25))
    expect_identical(prepared$comparison[, 1], c(A = -1, B = 1))
    expect_identical(SummarizedExperiment::assay(experiment, "quant"), assay_before)
    expect_identical(experiment, experiment_before)
})

test_that("balanced groups and expected sample counts are validated", {
    experiment <- make_missbayes_experiment()
    unbalanced <- experiment[, -1]
    expect_error(
        PolySTest:::prepare_missbayes_input(
            unbalanced,
            list(reference = "A", target = "B"),
            paired = FALSE
        ),
        "expected 6 samples"
    )

    duplicated_replicate <- experiment
    SummarizedExperiment::colData(duplicated_replicate)$Replicate[3] <- 1
    expect_error(
        PolySTest:::prepare_missbayes_input(
            duplicated_replicate,
            list(reference = "A", target = "B"),
            paired = FALSE
        ),
        "unique within each condition"
    )
})

test_that("normalization uses inclusive calls and reinserts unestimable rows", {
    prepared <- PolySTest:::prepare_missbayes_input(
        make_missbayes_experiment(),
        list(reference = "A", target = "B"),
        paired = FALSE,
        alpha = 0.05
    )
    normalized <- PolySTest:::normalize_missbayes_output(
        list(B_vs_A = make_missbayes_raw()),
        prepared
    )
    result <- normalized$results

    expect_identical(
        result$decision,
        c(
            "up", "down", "practically_unchanged", "uncertain",
            NA_character_, NA_character_
        )
    )
    expect_equal(result$posterior_error_probability[1:3], c(0.05, 0.04, 0.05))
    expect_equal(result$directional_local_fdr[1:2], c(0.05, 0.04))
    expect_true(is.na(result$directional_local_fdr[3]))
    expect_true(all(is.na(result$posterior_error_probability[4:6])))
    expect_identical(
        result$fit_status,
        c(rep("estimated", 4), "fit_failed", "not_estimable")
    )
    expect_equal(
        normalized$summary$estimated_bayesian_directional_fdr,
        mean(c(0.05, 0.04))
    )
    expect_identical(normalized$summary$directional_call_count, 2L)
    expect_identical(normalized$summary$up_count, 1L)
    expect_identical(normalized$summary$down_count, 1L)
    expect_identical(normalized$summary$practically_unchanged_count, 1L)
    expect_identical(normalized$summary$uncertain_count, 1L)
    expect_identical(normalized$summary$not_estimable_count, 1L)
    expect_identical(normalized$summary$fit_failed_count, 1L)
    expect_identical(normalized$summary$poor_convergence_count, 1L)
    expect_identical(normalized$summary$moderate_convergence_count, 1L)
    expect_identical(
        sum(unlist(normalized$summary[c(
            "up_count", "down_count", "practically_unchanged_count",
            "uncertain_count"
        )], use.names = FALSE)),
        sum(result$fit_status == "estimated")
    )
    expect_identical(
        sum(unlist(normalized$summary[c(
            "not_estimable_count", "fit_failed_count"
        )], use.names = FALSE)) + sum(result$fit_status == "estimated"),
        nrow(result)
    )
    expect_equal(
        unname(rowSums(result[1:4, c(
            "probability_below_rope",
            "probability_within_rope",
            "probability_above_rope"
        )])),
        rep(1, 4)
    )
    expect_false(any(c("p_value", "q_value", "FDR") %in% names(result)))
})

test_that("raw output is reordered only after feature identities match", {
    prepared <- PolySTest:::prepare_missbayes_input(
        make_missbayes_experiment(),
        list(reference = "A", target = "B"),
        paired = FALSE
    )
    raw <- make_missbayes_raw()
    shuffled <- raw[c(3L, 1L, 5L, 2L, 4L), , drop = FALSE]

    normalized <- PolySTest:::normalize_missbayes_output(shuffled, prepared)

    expect_identical(rownames(normalized$raw), prepared$estimable_feature_ids)
    expect_identical(normalized$raw$Median, raw$Median)
    expect_identical(
        normalized$results$posterior_median_log2_fc[1:4],
        raw$Median[1:4]
    )
})

test_that("raw output rejects wrong and default sequential identifiers", {
    prepared <- PolySTest:::prepare_missbayes_input(
        make_missbayes_experiment(),
        list(reference = "A", target = "B"),
        paired = FALSE
    )
    wrong <- make_missbayes_raw()
    rownames(wrong)[5L] <- "wrong_feature"
    expect_error(
        PolySTest:::normalize_missbayes_output(wrong, prepared),
        paste0(
            "feature-identity mismatch.*Missing submitted identifiers: ",
            "\\[feature_5\\].*Unexpected returned identifiers: ",
            "\\[wrong_feature\\]"
        )
    )

    sequential <- make_missbayes_raw()
    rownames(sequential) <- NULL
    expect_error(
        PolySTest:::normalize_missbayes_output(sequential, prepared),
        paste0(
            "feature-identity mismatch.*Default sequential row names: yes.*",
            "Positional mapping is not permitted"
        )
    )
})

test_that("raw output rejects duplicate, blank and incomplete identifiers", {
    prepared <- PolySTest:::prepare_missbayes_input(
        make_missbayes_experiment(),
        list(reference = "A", target = "B"),
        paired = FALSE
    )

    duplicated <- make_missbayes_raw()
    attr(duplicated, "row.names") <- c(
        "feature_1", "feature_1", "feature_3", "feature_4", "feature_5"
    )
    expect_error(
        PolySTest:::normalize_missbayes_output(duplicated, prepared),
        "feature-identity mismatch.*Duplicate identifiers: \\[feature_1\\]"
    )

    blank <- make_missbayes_raw()
    attr(blank, "row.names") <- c(
        "feature_1", "", "feature_3", "feature_4", "feature_5"
    )
    expect_error(
        PolySTest:::normalize_missbayes_output(blank, prepared),
        "feature-identity mismatch.*Blank or missing returned identifiers: 1"
    )

    incomplete <- make_missbayes_raw()[-5L, , drop = FALSE]
    expect_error(
        PolySTest:::normalize_missbayes_output(incomplete, prepared),
        paste0(
            "feature-identity mismatch: submitted 5 feature identifiers ",
            "but received 4 rows.*Missing submitted identifiers: ",
            "\\[feature_5\\]"
        )
    )
})

test_that("output contracts reject invalid scales and missing fields", {
    prepared <- PolySTest:::prepare_missbayes_input(
        make_missbayes_experiment(),
        list(reference = "A", target = "B"),
        paired = FALSE
    )
    invalid <- make_missbayes_raw()
    invalid$pGtROPE[1] <- 94
    expect_error(
        PolySTest:::normalize_missbayes_output(invalid, prepared),
        "do not sum to 100 percent"
    )
    expect_error(
        PolySTest:::normalize_missbayes_output(
            make_missbayes_raw()[, -1],
            prepared
        ),
        "missing fields: HDI_Low"
    )
})

test_that("runner injects exact fixed arguments and requested R seed", {
    prepared <- PolySTest:::prepare_missbayes_input(
        make_missbayes_experiment(),
        list(reference = "A", target = "B"),
        paired = FALSE,
        seed = 123L
    )
    calls <- list()
    fake_analysis <- function(values, groups, comparisons, filter4NAs,
                              threshold, parallel, ROPE, n.adapt, burn.in,
                              n.iter, n.chains, mcmcDiag) {
        calls[[length(calls) + 1L]] <<- list(
            values = values,
            groups = groups,
            comparisons = comparisons,
            filter4NAs = filter4NAs,
            threshold = threshold,
            parallel = parallel,
            ROPE = ROPE,
            n.adapt = n.adapt,
            burn.in = burn.in,
            n.iter = n.iter,
            n.chains = n.chains,
            mcmcDiag = mcmcDiag,
            random_value = stats::runif(1)
        )
        list(B_vs_A = make_missbayes_raw())
    }

    first <- PolySTest:::run_missbayes_model(prepared, fake_analysis)
    second <- PolySTest:::run_missbayes_model(prepared, fake_analysis)
    expect_identical(first$results, second$results)
    expect_identical(calls[[1]]$random_value, calls[[2]]$random_value)
    expect_identical(calls[[1]]$filter4NAs, FALSE)
    expect_identical(calls[[1]]$threshold, 0)
    expect_identical(calls[[1]]$parallel, FALSE)
    expect_identical(calls[[1]]$mcmcDiag, TRUE)
    expect_identical(calls[[1]]$ROPE, c(-0.2, 0.2))
    expect_identical(calls[[1]]$n.adapt, 1000L)
    expect_identical(calls[[1]]$burn.in, 500L)
    expect_identical(calls[[1]]$n.iter, 10000L)
    expect_identical(calls[[1]]$n.chains, 2L)
})

test_that("adapter operations cannot mutate PolySTest state sentinels", {
    experiment_input <- make_missbayes_experiment()
    currse <- experiment_input
    FullReg <- data.frame(existing_polystest_result = 1:3)
    Comps <- list(
        allComps = matrix(c("A", "B"), nrow = 1),
        compNames = "B_vs_A"
    )
    before <- list(
        experiment_input = experiment_input,
        currse = currse,
        FullReg = FullReg,
        Comps = Comps
    )

    prepared <- PolySTest:::prepare_missbayes_input(
        experiment_input,
        list(reference = "A", target = "B"),
        paired = FALSE
    )
    PolySTest:::normalize_missbayes_output(make_missbayes_raw(), prepared)

    expect_identical(experiment_input, before$experiment_input)
    expect_identical(currse, before$currse)
    expect_identical(FullReg, before$FullReg)
    expect_identical(Comps, before$Comps)
})
