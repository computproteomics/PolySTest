run_contract <- identical(
    tolower(Sys.getenv(
        "POLYSTEST_RUN_MISSBAYES_BACKGROUND_CONTRACT",
        "false"
    )),
    "true"
)
if (!run_contract) {
    message(
        "MissBayes background contract skipped. Set ",
        "POLYSTEST_RUN_MISSBAYES_BACKGROUND_CONTRACT=true to run it."
    )
    quit(save = "no", status = 0L)
}

required <- c(
    "PolySTest", "missBayes", "rjags", "mirai", "promises", "later",
    "SummarizedExperiment", "S4Vectors"
)
missing_packages <- required[!vapply(
    required,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
)]
if (length(missing_packages) > 0L) {
    stop(
        "Background contract dependencies missing: ",
        paste(missing_packages, collapse = ", ")
    )
}

feature_count <- 20L
replicate_count <- 3L
feature_ids <- paste0("background_feature_", seq_len(feature_count))
sample_names <- c("A_1", "B_1", "A_2", "B_2", "A_3", "B_3")
baseline <- seq(18.1, 21.9, length.out = feature_count)
effects <- rep(c(-0.7, -0.35, 0, 0.35, 0.7), length.out = feature_count)
offsets <- c(-0.18, 0.03, 0.15)
values <- matrix(
    NA_real_,
    nrow = feature_count + 1L,
    ncol = length(sample_names),
    dimnames = list(c(feature_ids, "background_all_missing"), sample_names)
)
for (index in seq_len(feature_count)) {
    values[index, c(1L, 3L, 5L)] <- baseline[index] + offsets
    values[index, c(2L, 4L, 6L)] <-
        baseline[index] + effects[index] + rev(offsets)
}
values[cbind(c(1L, 2L, 4L, 7L, 11L, 16L), c(1L, 3L, 5L, 2L, 4L, 6L))] <- NA

sample_data <- S4Vectors::DataFrame(
    Condition = rep(c("A", "B"), replicate_count),
    Replicate = rep(seq_len(replicate_count), each = 2L),
    row.names = sample_names
)
experiment <- SummarizedExperiment::SummarizedExperiment(
    assays = list(quant = values),
    colData = sample_data
)
S4Vectors::metadata(experiment) <- list(
    NumCond = 2L,
    NumReps = replicate_count
)

state <- PolySTest:::missbayes_register_experiment(
    PolySTest:::new_missbayes_state()
)
prepared <- PolySTest:::missbayes_prepare_run(
    state = state,
    experiment_input = experiment,
    comparison_snapshot = list(reference = "A", target = "B"),
    paired = FALSE
)

runtime <- PolySTest:::configure_missbayes_runtime(workers = 1L)
runtime_again <- PolySTest:::configure_missbayes_runtime(workers = 2L)
if (!identical(runtime_again$workers, 1L)) {
    stop("MissBayes runtime was reconfigured instead of reusing its pool.")
}
host_pid <- Sys.getpid()
resolved <- NULL
rejected <- NULL
contract_server <- function(input, output, session) {
    task <- shiny::ExtendedTask$new(function(payload) {
        PolySTest:::submit_missbayes_task(payload)
    })
    shiny::observe({
        task_status <- task$status()
        if (identical(task_status, "success")) {
            resolved <<- task$result()
        } else if (identical(task_status, "error")) {
            rejected <<- tryCatch(task$result(), error = identity)
        }
    })
    session$userData$missbayes_task <- task
}
shiny::testServer(contract_server, {
    session$userData$missbayes_task$invoke(prepared$payload)
    deadline <- Sys.time() + 600
    while (is.null(resolved) && is.null(rejected) && Sys.time() < deadline) {
        later::run_now(timeoutSecs = 0.1)
        session$flushReact()
    }
})
if (!is.null(rejected)) {
    stop("Background promise rejected: ", conditionMessage(rejected))
}
if (is.null(resolved)) {
    stop("Background MissBayes contract timed out after 600 seconds.")
}
if (!identical(resolved$status, "success")) {
    stop("Background MissBayes worker returned error: ", resolved$error)
}
if (identical(resolved$runtime$worker_pid, host_pid)) {
    stop("MissBayes executed in the host R process instead of a mirai daemon.")
}
if (!identical(
    resolved$settings,
    PolySTest:::missbayes_stage4_settings()
)) {
    stop("Background MissBayes did not preserve the fixed Stage 4 settings.")
}
if (!identical(resolved$run_id, prepared$payload$snapshot$run_id) ||
    !identical(
        resolved$experiment_id,
        prepared$payload$snapshot$experiment_id
    )) {
    stop("Background result identities changed in transit.")
}
if (nrow(resolved$table) != nrow(values)) {
    stop("Background result table did not preserve all feature rows.")
}
expected_revision <- utils::packageDescription("PolySTest")[[
    "Config/PolySTest/missBayes-commit"
]]
if (!identical(
    resolved$metadata$missbayes_source_revision,
    expected_revision
)) {
    stop("Background result did not record the pinned MissBayes revision.")
}
if (!identical(
    resolved$table$fit_status[
        resolved$table$feature_id == "background_all_missing"
    ],
    "not_estimable"
)) {
    stop("Background worker did not reinsert the all-missing feature.")
}

cat(
    paste0(
        c(
            "background_contract_status=PASS",
            paste0("host_pid=", host_pid),
            paste0("worker_pid=", resolved$runtime$worker_pid),
            paste0("workers=", runtime$workers),
            paste0("run_id=", resolved$run_id),
            paste0("experiment_id=", resolved$experiment_id),
            paste0("comparison=", resolved$comparison$name),
            paste0("parallel=", resolved$settings$parallel),
            paste0("n.iter=", resolved$settings$n.iter),
            paste0("requested_seed=", resolved$metadata$requested_seed),
            paste0("r_version=", resolved$metadata$r_version),
            paste0(
                "missbayes_version=",
                resolved$metadata$missbayes_package_version
            ),
            paste0(
                "missbayes_source_revision=",
                resolved$metadata$missbayes_source_revision
            ),
            paste0("jags_version=", resolved$metadata$jags_version),
            paste0("elapsed_seconds=", resolved$runtime$elapsed_seconds),
            paste0("result_rows=", nrow(resolved$table))
        ),
        collapse = "\n"
    ),
    "\n",
    sep = ""
)
