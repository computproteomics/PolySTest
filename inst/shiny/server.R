# Use hommel test (see https://stats.stackexchange.com/questions/76643/combining-p-values-from-different-statistical-tests-applied-on-the-same-data)
# for details and then smallest p-value for results

library(DT)
library(circlize)
library(UpSetR)
library(matrixStats)
library(qvalue)
library(heatmaply)
library(SummarizedExperiment)
library(gplots)
library(jsonlite)
library(shinyjs)
library(PolySTest)

validate <- shiny::validate

options(shiny.maxRequestSize=2000*1024^2)
options(java.parameters="-Xss2560k")
# for debugging:
# options(shiny.reactlog=TRUE)

# One pool is shared by all Shiny sessions in this application process. mirai
# daemons exit automatically when their host process ends; they are not created
# or stopped per session or per invocation.
missBayesRuntime <- tryCatch(
  PolySTest:::configure_missbayes_runtime(),
  error = function(error) {
    message("MissBayes background runtime unavailable: ", conditionMessage(error))
    list(
      available = FALSE,
      workers = 0L,
      compute_profile = NULL,
      error = PolySTest:::missbayes_safe_error_message(error)
    )
  }
)

shinyServer(function(input, output, clientData, session) {

  # Reactive values and global variables
  currdata <- reactiveVal(NULL)  # Stores the current data content from file
  currse <- reactiveVal(NULL) # Stores data in SummarizedExperiment
  experimentInput <- reactiveVal(NULL) # Clean experiment for MissBayes snapshots
  FullReg <- reactiveVal(NULL)  # Output table
  obsadd <- NULL  # Placeholder for adding new comparison UI elements
  actFileName <- NULL  # Placeholder for the actual file name for input
  extdatatable <- reactiveVal(NULL)  # Stores external data table submitted to PolySTest via JSON message
  Comps <- reactiveValues(ind=vector(), num=NULL, RR=NULL, compNames=NULL, allComps=NULL)  # Stores comparison information
  currButton <- 0  # Current button state of input$button
  addCompButton <- 0  # Check whether new comparison button needs to be added
  NumTests <- 6  # Number of different statistical tests including the combined PolySTest
  TestCols <- c("#33AAAA","#33AA33","#AA3333","#AA33AA","#AAAA33","#3333AA")  # Colors for tests
  testNames <- c("limma","Miss Test","rank products","permutation test","t-test")
  testNames2 <- c("PolySTest",testNames)
  names(TestCols) <- testNames2
  addInfo <- NULL  # Additional information from the original table to be re-added after analysis
  proxy <- NULL # Access to data table
  heightSize <- reactiveVal(200)  # Height of the data table
  initialMissBayesState <- PolySTest:::new_missbayes_state()
  MissBayes <- reactiveValues(
    result = initialMissBayesState$result,
    status = initialMissBayesState$status,
    error = initialMissBayesState$error,
    run_id = initialMissBayesState$run_id,
    experiment_id = initialMissBayesState$experiment_id,
    snapshot = initialMissBayesState$snapshot,
    stale = initialMissBayesState$stale
  )
  MissBayesActivePayload <- reactiveVal(NULL)
  MissBayesInputError <- reactiveVal(NULL)
  MissBayesTask <- if (isTRUE(missBayesRuntime$available)) {
    ExtendedTask <- getExportedValue("shiny", "ExtendedTask")
    ExtendedTask$new(function(payload) {
      PolySTest:::submit_missbayes_task(payload)
    })
  } else {
    NULL
  }
  initialMissBayesPlotState <- PolySTest:::new_missbayes_plot_state()
  MissBayesPlot <- reactiveValues(
    status = initialMissBayesPlotState$status,
    error = initialMissBayesPlotState$error,
    plot = initialMissBayesPlotState$plot,
    feature_id = initialMissBayesPlotState$feature_id,
    plot_run_id = initialMissBayesPlotState$plot_run_id,
    experiment_id = initialMissBayesPlotState$experiment_id,
    source_missbayes_run_id =
      initialMissBayesPlotState$source_missbayes_run_id,
    source_missbayes_experiment_id =
      initialMissBayesPlotState$source_missbayes_experiment_id,
    comparison = initialMissBayesPlotState$comparison,
    rope = initialMissBayesPlotState$rope,
    seed = initialMissBayesPlotState$seed,
    source_result_stale = initialMissBayesPlotState$source_result_stale,
    stale = initialMissBayesPlotState$stale
  )
  MissBayesPlotActivePayload <- reactiveVal(NULL)
  MissBayesPlotInputError <- reactiveVal(NULL)
  MissBayesPlotTask <- if (isTRUE(missBayesRuntime$available)) {
    ExtendedTask <- getExportedValue("shiny", "ExtendedTask")
    ExtendedTask$new(function(payload) {
      PolySTest:::submit_missbayes_plot_task(payload)
    })
  } else {
    NULL
  }

  getMissBayesState <- function() {
    isolate(list(
      result = MissBayes$result,
      status = MissBayes$status,
      error = MissBayes$error,
      run_id = MissBayes$run_id,
      experiment_id = MissBayes$experiment_id,
      snapshot = MissBayes$snapshot,
      stale = MissBayes$stale
    ))
  }

  setMissBayesState <- function(state) {
    MissBayes$result <- state$result
    MissBayes$status <- state$status
    MissBayes$error <- state$error
    MissBayes$run_id <- state$run_id
    MissBayes$experiment_id <- state$experiment_id
    MissBayes$snapshot <- state$snapshot
    MissBayes$stale <- state$stale
    invisible(state)
  }

  getMissBayesPlotState <- function() {
    isolate(list(
      status = MissBayesPlot$status,
      error = MissBayesPlot$error,
      plot = MissBayesPlot$plot,
      feature_id = MissBayesPlot$feature_id,
      plot_run_id = MissBayesPlot$plot_run_id,
      experiment_id = MissBayesPlot$experiment_id,
      source_missbayes_run_id = MissBayesPlot$source_missbayes_run_id,
      source_missbayes_experiment_id =
        MissBayesPlot$source_missbayes_experiment_id,
      comparison = MissBayesPlot$comparison,
      rope = MissBayesPlot$rope,
      seed = MissBayesPlot$seed,
      source_result_stale = MissBayesPlot$source_result_stale,
      stale = MissBayesPlot$stale
    ))
  }

  setMissBayesPlotState <- function(state) {
    MissBayesPlot$status <- state$status
    MissBayesPlot$error <- state$error
    MissBayesPlot$plot <- state$plot
    MissBayesPlot$feature_id <- state$feature_id
    MissBayesPlot$plot_run_id <- state$plot_run_id
    MissBayesPlot$experiment_id <- state$experiment_id
    MissBayesPlot$source_missbayes_run_id <- state$source_missbayes_run_id
    MissBayesPlot$source_missbayes_experiment_id <-
      state$source_missbayes_experiment_id
    MissBayesPlot$comparison <- state$comparison
    MissBayesPlot$rope <- state$rope
    MissBayesPlot$seed <- state$seed
    MissBayesPlot$source_result_stale <- state$source_result_stale
    MissBayesPlot$stale <- state$stale
    invisible(state)
  }

  storeMissBayesExperiment <- function(experiment) {
    cleanExperiment <- PolySTest:::clone_missbayes_experiment_input(experiment)
    state <- PolySTest:::missbayes_register_experiment(getMissBayesState())
    experimentInput(cleanExperiment)
    MissBayesActivePayload(NULL)
    MissBayesInputError(NULL)
    setMissBayesState(state)
    setMissBayesPlotState(PolySTest:::missbayes_plot_register_experiment(
      getMissBayesPlotState(),
      state$experiment_id
    ))
    MissBayesPlotActivePayload(NULL)
    MissBayesPlotInputError(NULL)
    invisible(cleanExperiment)
  }

  runMissBayesMock <- function(forceFailure = FALSE) {
    state <- getMissBayesState()
    snapshot <- PolySTest:::create_missbayes_snapshot(
      experiment_input = isolate(experimentInput()),
      comparison_snapshot = isolate(Comps$allComps),
      paired = isolate(input$is_paired),
      experiment_id = state$experiment_id,
      run_id = state$run_id + 1L
    )
    runningState <- PolySTest:::missbayes_begin_run(state, snapshot)
    setMissBayesState(runningState)

    tryCatch({
      result <- PolySTest:::run_missbayes_mock(snapshot, forceFailure)
      acceptedState <- PolySTest:::missbayes_accept_success(
        getMissBayesState(),
        result
      )
      setMissBayesState(acceptedState)
    }, error = function(error) {
      acceptedState <- PolySTest:::missbayes_accept_error(
        getMissBayesState(),
        snapshot$run_id,
        snapshot$experiment_id,
        error
      )
      setMissBayesState(acceptedState)
    })

    invisible(getMissBayesState())
  }

  submitPreparedMissBayesRun <- function(preparedRun, taskInvoker = NULL) {
    if (is.null(taskInvoker) && is.null(MissBayesTask)) {
      runtimeError <- missBayesRuntime$error
      if (is.null(runtimeError) || !nzchar(runtimeError)) {
        runtimeError <- "The MissBayes background runtime is unavailable."
      }
      stop(runtimeError)
    }
    MissBayesInputError(NULL)
    MissBayesActivePayload(preparedRun$payload)
    setMissBayesState(preparedRun$state)
    invocationError <- tryCatch({
      if (is.null(taskInvoker)) {
        MissBayesTask$invoke(preparedRun$payload)
      } else {
        taskInvoker(preparedRun$payload)
      }
      NULL
    }, error = identity)
    if (inherits(invocationError, "condition")) {
      failedState <- PolySTest:::missbayes_accept_error(
        getMissBayesState(),
        preparedRun$payload$snapshot$run_id,
        preparedRun$payload$snapshot$experiment_id,
        PolySTest:::missbayes_safe_error_message(invocationError)
      )
      setMissBayesState(failedState)
      MissBayesActivePayload(NULL)
      stop(invocationError)
    }
    invisible(getMissBayesState())
  }

  runMissBayes <- function(
    comparisonSnapshot = isolate(Comps$allComps),
    settings = PolySTest:::missbayes_stage4_settings(),
    alpha = PolySTest:::missbayes_stage5_default_alpha(),
    paired = isolate(input$is_paired),
    taskInvoker = NULL
  ) {
    preparedRun <- PolySTest:::missbayes_prepare_run(
      state = getMissBayesState(),
      experiment_input = isolate(experimentInput()),
      comparison_snapshot = comparisonSnapshot,
      paired = paired,
      settings = settings,
      alpha = alpha,
      requested_seed = PolySTest:::missbayes_stage4_seed()
    )
    submitPreparedMissBayesRun(preparedRun, taskInvoker)
  }

  observe({
    if (is.null(MissBayesTask)) {
      return()
    }
    taskStatus <- MissBayesTask$status()
    if (identical(taskStatus, "success")) {
      outcome <- MissBayesTask$result()
      isolate({
        acceptedState <- PolySTest:::missbayes_accept_task_outcome(
          getMissBayesState(),
          outcome
        )
        setMissBayesState(acceptedState)
        if (!identical(acceptedState$status, "running")) {
          MissBayesActivePayload(NULL)
        }
      })
    } else if (identical(taskStatus, "error")) {
      error <- tryCatch(MissBayesTask$result(), error = identity)
      isolate({
        state <- getMissBayesState()
        acceptedState <- PolySTest:::missbayes_accept_error(
          state,
          state$run_id,
          state$experiment_id,
          PolySTest:::missbayes_safe_error_message(error)
        )
        setMissBayesState(acceptedState)
        if (!identical(acceptedState$status, "running")) {
          MissBayesActivePayload(NULL)
        }
      })
    }
  })

  submitPreparedMissBayesPlotRun <- function(preparedRun, taskInvoker = NULL) {
    if (is.null(taskInvoker) && is.null(MissBayesPlotTask)) {
      runtimeError <- missBayesRuntime$error
      if (is.null(runtimeError) || !nzchar(runtimeError)) {
        runtimeError <- "The MissBayes background runtime is unavailable."
      }
      stop(runtimeError)
    }
    MissBayesPlotInputError(NULL)
    MissBayesPlotActivePayload(preparedRun$payload)
    setMissBayesPlotState(preparedRun$state)
    invocationError <- tryCatch({
      if (is.null(taskInvoker)) {
        MissBayesPlotTask$invoke(preparedRun$payload)
      } else {
        taskInvoker(preparedRun$payload)
      }
      NULL
    }, error = identity)
    if (inherits(invocationError, "condition")) {
      outcome <- PolySTest:::.missbayes_plot_error_outcome(
        preparedRun$payload,
        invocationError
      )
      setMissBayesPlotState(PolySTest:::missbayes_accept_plot_outcome(
        getMissBayesPlotState(),
        outcome
      ))
      MissBayesPlotActivePayload(NULL)
      stop(invocationError)
    }
    invisible(getMissBayesPlotState())
  }

  runMissBayesPlot <- function(featureId, taskInvoker = NULL) {
    preparedRun <- PolySTest:::prepare_missbayes_plot_run(
      plot_state = getMissBayesPlotState(),
      missbayes_state = getMissBayesState(),
      experiment_input = isolate(experimentInput()),
      selected_feature_id = featureId,
      requested_seed = PolySTest:::missbayes_stage6_plot_seed()
    )
    submitPreparedMissBayesPlotRun(preparedRun, taskInvoker)
  }

  observe({
    if (is.null(MissBayesPlotTask)) {
      return()
    }
    taskStatus <- MissBayesPlotTask$status()
    if (identical(taskStatus, "success")) {
      outcome <- MissBayesPlotTask$result()
      isolate({
        acceptedState <- PolySTest:::missbayes_accept_plot_outcome(
          getMissBayesPlotState(),
          outcome
        )
        setMissBayesPlotState(acceptedState)
        if (!identical(acceptedState$status, "running")) {
          MissBayesPlotActivePayload(NULL)
        }
      })
    } else if (identical(taskStatus, "error")) {
      error <- tryCatch(MissBayesPlotTask$result(), error = identity)
      isolate({
        payload <- MissBayesPlotActivePayload()
        if (!is.null(payload)) {
          outcome <- PolySTest:::.missbayes_plot_error_outcome(payload, error)
          acceptedState <- PolySTest:::missbayes_accept_plot_outcome(
            getMissBayesPlotState(),
            outcome
          )
          setMissBayesPlotState(acceptedState)
          if (!identical(acceptedState$status, "running")) {
            MissBayesPlotActivePayload(NULL)
          }
        }
      })
    }
  })

  session$userData$missbayes_stage3 <- list(
    state = getMissBayesState,
    experiment_input = function() isolate(experimentInput()),
    run_mock = runMissBayesMock
  )
  session$userData$missbayes_stage4 <- list(
    state = getMissBayesState,
    experiment_input = function() isolate(experimentInput()),
    run = runMissBayes,
    task_status = function() {
      if (is.null(MissBayesTask)) "unavailable" else MissBayesTask$status()
    },
    runtime = missBayesRuntime
  )

  currentMissBayesState <- reactive(list(
    result = MissBayes$result,
    status = MissBayes$status,
    error = MissBayes$error,
    run_id = MissBayes$run_id,
    experiment_id = MissBayes$experiment_id,
    snapshot = MissBayes$snapshot,
    stale = MissBayes$stale
  ))

  currentMissBayesPlotState <- reactive(list(
    status = MissBayesPlot$status,
    error = MissBayesPlot$error,
    plot = MissBayesPlot$plot,
    feature_id = MissBayesPlot$feature_id,
    plot_run_id = MissBayesPlot$plot_run_id,
    experiment_id = MissBayesPlot$experiment_id,
    source_missbayes_run_id = MissBayesPlot$source_missbayes_run_id,
    source_missbayes_experiment_id =
      MissBayesPlot$source_missbayes_experiment_id,
    comparison = MissBayesPlot$comparison,
    rope = MissBayesPlot$rope,
    seed = MissBayesPlot$seed,
    source_result_stale = MissBayesPlot$source_result_stale,
    stale = MissBayesPlot$stale
  ))

  missBayesComparisonChoices <- reactive({
    PolySTest:::missbayes_comparison_choices(Comps$allComps)
  })

  output$missbayes_comparison_ui <- renderUI({
    choices <- missBayesComparisonChoices()
    selector <- selectInput(
      "missbayes_comparison",
      "Comparison",
      choices = stats::setNames(choices$value, choices$label),
      selected = if (nrow(choices) > 0L) choices$value[[1L]] else NULL,
      selectize = FALSE
    )
    if (nrow(choices) == 0L) shinyjs::disabled(selector) else selector
  })

  output$missbayes_comparison_message <- renderUI({
    if (nrow(missBayesComparisonChoices()) == 0L) {
      tags$p(
        class = "text-warning",
        "No valid comparison is available yet. Configure a comparison in ",
        "the PolySTest input panel first."
      )
    }
  })

  output$missbayes_paired_message <- renderUI({
    if (isTRUE(input$is_paired)) {
      tags$div(
        class = "alert alert-warning",
        role = "alert",
        tags$strong("Paired design blocked. "),
        "The current MissBayes integration supports unpaired designs only."
      )
    }
  })

  output$missbayes_runtime_message <- renderUI({
    if (!isTRUE(missBayesRuntime$available)) {
      tags$div(
        class = "alert alert-danger",
        role = "alert",
        tags$strong("Background runtime unavailable. "),
        missBayesRuntime$error
      )
    }
  })

  observe({
    canRun <- isTRUE(missBayesRuntime$available) &&
      !isTRUE(input$is_paired) &&
      !is.null(experimentInput()) &&
      nrow(missBayesComparisonChoices()) > 0L
    shinyjs::toggleState("run_missbayes", condition = canRun)
  })

  runMissBayesFromControls <- function(
    selection,
    ropeHalfWidth,
    alpha,
    paired,
    taskInvoker = NULL
  ) {
    preparedRun <- PolySTest:::prepare_missbayes_stage5_run(
      state = getMissBayesState(),
      experiment_input = isolate(experimentInput()),
      all_comparisons = isolate(Comps$allComps),
      selection = selection,
      paired = paired,
      rope_half_width = ropeHalfWidth,
      alpha = alpha,
      requested_seed = PolySTest:::missbayes_stage4_seed()
    )
    submitPreparedMissBayesRun(preparedRun, taskInvoker)
  }

  observeEvent(input$run_missbayes, {
    tryCatch(
      runMissBayesFromControls(
        selection = input$missbayes_comparison,
        ropeHalfWidth = input$missbayes_rope_half_width,
        alpha = input$missbayes_alpha,
        paired = input$is_paired
      ),
      error = function(error) {
        message <- PolySTest:::missbayes_safe_error_message(error)
        MissBayesInputError(message)
        showNotification(message, type = "error", duration = 8)
      }
    )
  }, ignoreInit = TRUE)

  missBayesStatusView <- reactive({
    PolySTest:::missbayes_status_view(
      currentMissBayesState(),
      active_payload = MissBayesActivePayload(),
      input_error = MissBayesInputError()
    )
  })

  output$missbayes_stale_banner <- renderUI({
    view <- missBayesStatusView()
    if (isTRUE(view$stale)) {
      tags$div(
        class = "alert alert-warning missbayes-stale-banner",
        role = "alert",
        tags$strong("Previous/stale MissBayes result. "),
        "The displayed table and CSV are from an earlier successful run and ",
        "do not represent the current successful state."
      )
    }
  })

  output$missbayes_status <- renderUI({
    view <- missBayesStatusView()
    statusClass <- switch(
      view$status,
      idle = "info",
      running = "warning",
      success = "success",
      error = "danger"
    )
    details <- list()
    if (!is.null(view$parameters)) {
      details <- list(
        tags$dt("Comparison"),
        tags$dd(view$parameters$comparison$name),
        tags$dt("ROPE"),
        tags$dd(paste0(
          "[", format(view$parameters$rope[[1L]], trim = TRUE), ", ",
          format(view$parameters$rope[[2L]], trim = TRUE), "]"
        )),
        tags$dt("Posterior-error cutoff"),
        tags$dd(format(view$parameters$alpha, trim = TRUE))
      )
    }
    if (identical(view$status, "success") && !is.null(MissBayes$result$runtime)) {
      details <- c(
        details,
        list(
          tags$dt("Runtime"),
          tags$dd(paste0(
            format(round(MissBayes$result$runtime$elapsed_seconds, 2), trim = TRUE),
            " seconds"
          ))
        )
      )
    }
    summaryTags <- list()
    if (!is.null(view$summary)) {
      summary <- view$summary
      directionalFdr <- summary$estimated_bayesian_directional_fdr
      directionalFdr <- if (length(directionalFdr) == 1L &&
                            is.finite(directionalFdr)) {
        format(round(directionalFdr, 4), trim = TRUE)
      } else {
        "Not calculable (no directional calls)"
      }
      summaryTags <- list(
        tags$h5("Result summary"),
        tags$dl(
          class = "dl-horizontal",
          tags$dt("Estimated"), tags$dd(summary$estimated_count),
          tags$dt("Not estimable"), tags$dd(summary$not_estimable_count),
          tags$dt("Fit failed"), tags$dd(summary$fit_failed_count),
          tags$dt("Poor convergence"), tags$dd(summary$poor_convergence_count),
          tags$dt("Moderate convergence"), tags$dd(summary$moderate_convergence_count),
          tags$dt("Up"), tags$dd(summary$up_count),
          tags$dt("Down"), tags$dd(summary$down_count),
          tags$dt("Practically unchanged"),
          tags$dd(summary$practically_unchanged_count),
          tags$dt("Uncertain"), tags$dd(summary$uncertain_count),
          tags$dt("Estimated Bayesian directional FDR"),
          tags$dd(directionalFdr)
        )
      )
    }
    tags$div(
      class = paste("alert", paste0("alert-", statusClass)),
      role = "status",
      tags$strong(view$headline),
      tags$p(view$message),
      if (length(details) > 0L) tags$dl(class = "dl-horizontal", details),
      summaryTags
    )
  })

  output$missbayes_results_table <- DT::renderDataTable({
    req(MissBayes$result)
    table <- PolySTest:::missbayes_display_table(MissBayes$result)
    probabilityColumns <- grep("Probability|directional local FDR", names(table))
    posteriorErrorColumn <- which(names(table) == "Posterior error probability")
    probabilityColumns <- unique(c(probabilityColumns, posteriorErrorColumn))
    numericColumns <- which(vapply(table, is.numeric, logical(1)))
    widget <- DT::datatable(
      table,
      rownames = FALSE,
      filter = list(position = "top", clear = FALSE),
      selection = list(mode = "single", target = "row"),
      options = list(
        scrollX = TRUE,
        autoWidth = TRUE,
        pageLength = 10,
        lengthMenu = c(5, 10, 25, 50, 100),
        order = list()
      ),
      class = "compact stripe"
    )
    if (length(numericColumns) > 0L) {
      widget <- DT::formatSignif(widget, numericColumns, digits = 5)
    }
    if (length(probabilityColumns) > 0L) {
      widget <- DT::formatRound(widget, probabilityColumns, digits = 4)
    }
    widget
  })

  selectedMissBayesFeatureId <- reactive({
    if (is.null(MissBayes$result)) {
      return(NULL)
    }
    PolySTest:::missbayes_selected_feature_id(
      PolySTest:::missbayes_display_table(MissBayes$result),
      input$missbayes_results_table_rows_selected
    )
  })

  missBayesPlotEligibility <- reactive({
    PolySTest:::missbayes_plot_eligibility(
      currentMissBayesState(),
      experimentInput(),
      selectedMissBayesFeatureId()
    )
  })

  observe({
    eligibility <- missBayesPlotEligibility()
    shinyjs::toggleState(
      "generate_missbayes_plot",
      condition = isTRUE(missBayesRuntime$available) &&
        isTRUE(eligibility$eligible)
    )
  })

  observeEvent(input$generate_missbayes_plot, {
    tryCatch(
      runMissBayesPlot(selectedMissBayesFeatureId()),
      error = function(error) {
        message <- PolySTest:::missbayes_safe_error_message(error)
        MissBayesPlotInputError(message)
        showNotification(message, type = "error", duration = 8)
      }
    )
  }, ignoreInit = TRUE)

  missBayesPlotStatusView <- reactive({
    PolySTest:::missbayes_plot_status_view(
      currentMissBayesPlotState(),
      selected_feature_id = selectedMissBayesFeatureId(),
      missbayes_state = currentMissBayesState()
    )
  })

  output$missbayes_plot_selection_status <- renderUI({
    inputError <- MissBayesPlotInputError()
    if (!is.null(inputError)) {
      return(tags$p(class = "text-danger", inputError))
    }
    eligibility <- missBayesPlotEligibility()
    if (!isTRUE(eligibility$eligible)) {
      return(tags$p(class = "text-muted", eligibility$reason))
    }
    if (isTRUE(eligibility$source_result_stale)) {
      return(tags$p(
        class = "text-warning",
        tags$strong(paste0("Selected feature: ", eligibility$feature_id, ". ")),
        "This row belongs to the previous/stale MissBayes result. The refit ",
        "will use that result's retained comparison and ROPE."
      ))
    }
    tags$p(
      class = "text-success",
      tags$strong(paste0("Selected feature: ", eligibility$feature_id, ". ")),
      "Ready for an explicit posterior refit."
    )
  })

  output$missbayes_plot_status <- renderUI({
    view <- missBayesPlotStatusView()
    statusClass <- switch(
      view$status,
      idle = "info",
      running = "warning",
      success = "success",
      error = "danger"
    )
    details <- list()
    if (!is.null(view$requested_feature_id)) {
      details <- c(details, list(
        tags$dt("Requested feature"), tags$dd(view$requested_feature_id)
      ))
    }
    if (!is.null(view$requested_comparison)) {
      details <- c(details, list(
        tags$dt("Comparison"),
        tags$dd(view$requested_comparison$name)
      ))
    }
    if (!is.null(view$requested_rope)) {
      details <- c(details, list(
        tags$dt("ROPE"),
        tags$dd(paste0(
          "[", format(view$requested_rope[[1L]], trim = TRUE), ", ",
          format(view$requested_rope[[2L]], trim = TRUE), "]"
        ))
      ))
    }
    if (!is.null(view$requested_seed)) {
      details <- c(details, list(
        tags$dt("Refit seed"), tags$dd(view$requested_seed)
      ))
    }
    staleNotice <- NULL
    if (isTRUE(view$plot_stale) && isTRUE(view$has_plot)) {
      staleNotice <- tags$p(
        class = "text-warning",
        tags$strong("Previous/stale posterior plot. "),
        paste0(
          "The displayed image remains identified as feature ",
          view$displayed_feature_id,
          " and is not relabelled for the current selection."
        )
      )
    }
    tags$div(
      class = paste("alert", paste0("alert-", statusClass)),
      role = "status",
      tags$strong(view$headline),
      tags$p(view$message),
      if (length(details) > 0L) tags$dl(class = "dl-horizontal", details),
      staleNotice
    )
  })

  output$missbayes_posterior_plot <- renderImage({
    view <- missBayesPlotStatusView()
    req(isTRUE(view$has_plot))
    PolySTest:::missbayes_plot_image_response(view$plot)
  }, deleteFile = TRUE)

  output$missbayes_download_ui <- renderUI({
    if (!is.null(MissBayes$result)) {
      tagList(
        downloadButton(
          "downloadMissBayesData",
          if (isTRUE(missBayesStatusView()$stale)) {
            "Download previous/stale MissBayes CSV"
          } else {
            "Download MissBayes CSV"
          },
          style = "background-color:#FFED66"
        )
      )
    }
  })

  output$downloadMissBayesData <- downloadHandler(
    filename = function() {
      req(MissBayes$result)
      PolySTest:::missbayes_csv_filename(MissBayes$result)
    },
    content = function(file) {
      req(MissBayes$result)
      utils::write.csv(
        PolySTest:::missbayes_csv_export(MissBayes$result),
        file,
        row.names = FALSE,
        na = ""
      )
    }
  )

  session$userData$missbayes_stage5 <- list(
    state = getMissBayesState,
    status_view = function() isolate(missBayesStatusView()),
    display_table = function() isolate({
      if (is.null(MissBayes$result)) NULL else
        PolySTest:::missbayes_display_table(MissBayes$result)
    }),
    csv = function() isolate({
      if (is.null(MissBayes$result)) NULL else
        PolySTest:::missbayes_csv_export(MissBayes$result)
    }),
    run_values = function(selection, rope_half_width, alpha, paired = FALSE,
                          task_invoker = function(payload) invisible(payload)) {
      isolate(runMissBayesFromControls(
        selection,
        rope_half_width,
        alpha,
        paired,
        taskInvoker = task_invoker
      ))
    },
    set_test_context = function(experiment, comparisons,
                                polystest_result = NULL) isolate({
      currse(experiment)
      FullReg(polystest_result)
      Comps$allComps <- comparisons
      Comps$compNames <- PolySTest:::missbayes_comparison_choices(comparisons)$label
      Comps$num <- nrow(comparisons)
      storeMissBayesExperiment(experiment)
    }),
    polystest_state = function() isolate(list(
      currse = currse(),
      FullReg = FullReg()
    ))
  )

  session$userData$missbayes_stage6 <- list(
    state = getMissBayesPlotState,
    status_view = function() isolate(missBayesPlotStatusView()),
    selected_feature_id = function() isolate(selectedMissBayesFeatureId()),
    eligibility = function() isolate(missBayesPlotEligibility()),
    run_feature = function(feature_id,
                           task_invoker = function(payload) invisible(payload)) {
      isolate(runMissBayesPlot(feature_id, taskInvoker = task_invoker))
    },
    accept_outcome = function(outcome) isolate({
      accepted <- PolySTest:::missbayes_accept_plot_outcome(
        getMissBayesPlotState(),
        outcome
      )
      setMissBayesPlotState(accepted)
      accepted
    }),
    polystest_state = function() isolate(list(
      currse = currse(),
      FullReg = FullReg()
    ))
  )

  # Render text outputs
  output$messages <- renderText("")
  output$thead <- renderText("Multiple statistical tests for the detection
                             for differentially regulated features")
  output$description <- renderText("The methods are designed to carry out
                                   statistical tests on data with few
                                   replicates and high amounts of missing values.")

  output$description2 <- renderText("We recommend this method for datasets with a minimum of 1000 features (rows of the table) and at least 3 replicates. The method is based on ratios between features within the replicate, i.e. the tests are carried out on paired tests.")
  output$description3 <- renderText("For details, see <i>manuscript in preparation</i>")
  output$description4 <- renderText("Data input: Data table of <b>log-transformed</b> (quantitative) omics data (csv file) with separate columns for feature information and quantification values. If row names is set, then the first column of the csv file provides unique features names (no duplicates). Columns with quantifications follow after all other columns and start with columns number <i>First column for quantification</i>. The quantification values should be log-transformed intensity/abundance values (not ratios) which have been normalized to be comparable. Be aware that not normalized or wrongly normalized data might increase the number of false positives. The order of the columns is required to either be A1, A2, A3, ..., B1, B2, B3, ... or A1, B1, C1, ..., where 1,2,3 ... are the conditions and A,B,... denote replicates. We require identical number of replicates per condtion. In the case of slight differing replicate numbers, add empty columns. The tests check for differentially regulated features versus the \"reference\" condition. For each comparison (log-ratio), we provide various visualizations for further investigation.")

  # Download data handler
  output$downloadData <- downloadHandler(
    filename = function() {
      validate(
        need(F, "No data")
      )
      paste("Results", Sys.Date(), ".csv", sep = "")
    },
    content = function(file) {
      write.csv(FullReg(), file)
    }
  )

  # Observe event for selecting example data
  observeEvent(input$example, {
    currdata("EXAMPLE")
  })


  # load external data if submitted
  observe({
    if (!is.null(input$extdata)) {
      isolate({
        jsonmessage <- fromJSON(input$extdata)
        # Loading parameters
        NumCond <- jsonmessage[["numcond"]]
        NumReps <- jsonmessage[["numrep"]]
        isPaired <- jsonmessage[["paired"]]
        isGrouped <- jsonmessage[["grouped"]]
        ColQuant <- jsonmessage[["firstquantcol"]]
        # reading data matrix
        expr_matr <- jsonmessage[["expr_matrix"]]
        print(names(expr_matr))
        output$fileInText <- renderText({
          validate(need(!is.null(expr_matr), "Uploaded data empty"))
          validate(need(length(expr_matr) > 1, "Uploaded data does not contain multiple columns"))
          validate(need(sum(duplicated(expr_matr[[1]]), na.rm = T) == 0, "Duplicated feature names in first column!"))
          tdat <- expr_matr[[1]]
          for (i in 2:length(expr_matr)) {
            validate(need(length(expr_matr[[i]]) == length(expr_matr[[1]]),
                          paste("Wrong array length of sample", names(expr_matr)[i])))
            if (i < ColQuant) {
              tdat <- data.frame(tdat, expr_matr[[i]])
            } else {
              tdat <- data.frame(tdat, as.numeric(expr_matr[[i]]))
            }
          }
          colnames(tdat) <- names(expr_matr)
          updateNumericInput(session, "NumCond", value = NumCond)
          updateNumericInput(session, "NumReps", value = NumReps)
          updateCheckboxInput(session, "is_paired", value = isPaired)
          updateCheckboxInput(session, "qcol_order", value = isGrouped)
          updateCheckboxInput(session, "ColQuant", value = ColQuant)
          extdatatable(tdat)
          print("Loaded external data")
          return(paste("Loaded external data"))
        })

      })
    }
  })


  # adding default UI elements for comparisons
  addCompUIs <- function(el, conditions) {
    print("addCompUIs")
    div(style="padding-right: 10px; padding-left: 0px;",id=paste("selall_",el,sep=""),
        fluidRow(
          column(12,align="left",style="padding:0px;",div(p(paste("Comparison ", el, ":",sep="")),h6(style = "display:inline;", icon("question-circle"))),
                 id=paste("selt_",el,sep=""),style="padding:0px;")
        ),
        fluidRow(
          column(4,align="center",style="padding:0px;",selectInput(paste("sels_",el,sep=""),label=NULL,
                                                                   choices = conditions,selected = conditions[el+1])),
          column(2,h5("vs")),
          column(4,align="center",style="padding:0px;",selectInput(paste("selr_",el,sep=""),
                                                                   label=NULL,
                                                                   choices = conditions,selected = conditions[1])),
          column(2,align="center",style="padding:0px;",actionButton(paste("selb_",el,sep=""),label=NULL,icon =icon("trash")))
        ))
  }

  observe({
    # input$example
    print("observe, read")
    output$messages <- renderText("")
    dat <- currdata()
    if (!is.null(input$in_file)) {
      dat <- input$in_file
      print("reading file")
      delim <- input$delimiter
      if (delim == "tab")
        delim <- "\t"
      if (length(dat) == 4) {
        actFileName <<- input$in_file$datapath
      }
      dat <- read.csv(actFileName,header=input$is_header,sep=delim,dec=input$digits,stringsAsFactors = F)
    } else if (!is.null(extdatatable())) {
      dat <- extdatatable()
      print(head(data))
    } else if (!is.null(actFileName)) {
      print("reading file")
      delim <- input$delimiter
      if (delim == "tab")
        delim <- "\t"
      dat <- read.csv(actFileName,header=input$is_header,sep=delim,dec=input$digits,stringsAsFactors = F)
    }
    NumReps <- input$NumReps
    NumCond <- input$NumCond
    if(is.na(NumReps)) NumReps <- 1
    if(is.na(NumCond)) NumCond <- 1

    ColQuant <- input$ColQuant
    isPaired <- input$is_paired
    print(head(dat,n=1))
    validate(need(!is.na(input$ColQuant),"Change 'First column for quantification'"))
    if (!is.null(dat)) {
      ndatcol <- 0
      if (unlist(dat)[1] == "EXAMPLE")  {
        actFileName <<- system.file("extdata", "LiverAllProteins.csv", package = "PolySTest")
        dat <- read.csv(actFileName,row.names=1)
        # limiting to only 500 rows
        dat <- dat[1:500, ]
        updateCollapse(session,"Input", open = "Statistical testing", close="Data input")
        updateNumericInput(session,"NumCond",value=4)
        NumCond <- 4
        updateNumericInput(session,"NumReps",value=3)
        NumReps <- 3
        updateCheckboxInput(session,"qcol_order",value=T)
        ndatcol <- 12
      } else  {
        FullReg(NULL)
        if (input$row.names){
          validate(need(sum(duplicated(dat[,1]),na.rm=T)==0,"Duplicated feature names in first column! You can avoid them by not using the option 'Row names'"))
          rownames(dat) <- dat[,1]
          dat <- dat[,2:ncol(dat)]
          # updateSliderInput(session,"QuantCol",max=ncol(dat)-2)
          # delete row with empty name
          dat <- dat[!rownames(dat)=="",]
          if (input$ColQuant > 2) {
            validate(need(input$ColQuant-2 <= ncol(dat), "To large 'First column for quantification'!"))
            addInfo <<- dat[,1:(input$ColQuant-2),drop=F]
            for (c in 1:ncol(addInfo))
              addInfo[,c] <- as.character(addInfo[,c])
            # print(head(addInfo))
            dat <- dat[,-(seq_len(input$ColQuant-2))]
          } else {
            addInfo <- NULL
          }

        } else {
          # updateSliderInput(session,"QuantCol",max=ncol(dat))
          rownames(dat) <- paste("feature",1:nrow(dat))

          if (input$ColQuant > 1) {
            validate(need(input$ColQuant-1 <= ncol(dat), "To large 'First column for quantification'!"))
            addInfo <<- dat[,1:(input$ColQuant-1),drop=F]
            for (c in 1:ncol(addInfo))
              addInfo[,c] <- as.character(addInfo[,c])

            dat <- dat[,-(1:(input$ColQuant-1))]
          }
        }

        ndatcol <- ncol(dat)
        if (!input$qcol_order) {
          print("reorder columns")
          validate(need(ncol(dat)>=NumCond*NumReps, "Not enough quantitative columns"))
          act_cols <- rep(0:(NumCond-1),NumReps)*NumReps+rep(1:(NumReps), each=NumCond)
          dat <- dat[,act_cols]
        }

        tncol <- 20
        if (!is.null(addInfo)) {
          tncol <- ncol(dat) + ncol(addInfo)
        } else {
          tncol <- ncol(dat)
        }
        updateNumericInput(session,"ColQuant",max=tncol)
        updateNumericInput(session,"NumCond",max=ncol(dat))
        updateNumericInput(session,"NumReps",max=ncol(dat))
        updateCollapse(session,"Input",open = "Data layout",close="Data input")
      }
      conditions <- paste("C",1:NumCond,sep="")

      for (i in 0:100) {
        removeUI(selector=paste("#selall_",i,sep=""),immediate=T)
      }
      Comps$num <- length(conditions)-1
      Comps$ind <- 1:(length(conditions)-1)
      print("Conditions:")
      for (el in (length(conditions)-1):1) {
        insertUI("#stat_comparisons","afterEnd",ui=tagList(addCompUIs(el,conditions)), immediate=T)
        addTooltip(session,id=paste("selt_",el,sep=""),title="Condition and reference condition which will be compared (taking log-ratios)",trigger="hover")
        addTooltip(session, paste("selall_",el,sep=""), "")
      }

      # add new UI elements for comparison
      if (!is.null(obsadd)) {
        print("obsadd")
        obsadd$destroy()
      }


      obsadd <<- observeEvent(input$addComp, {
        print("addComp")
        if (input$addComp == addCompButton)
          return()
        addCompButton <<- input$addComp


        ind <- 1
        if (length(Comps$ind)>0)
          ind <- min((1:100)[-Comps$ind])
        insertUI("#addComp","beforeBegin",ui=tagList(addCompUIs(ind,conditions)), immediate=T)
        addTooltip(session,id=paste("selt_",ind,sep=""),title="Condition and
                   reference condition which will be compared
                   (taking log-ratios)",trigger="hover")
        Comps$num <- Comps$num + 1
        Comps$ind <- c(Comps$ind, ind)

      })

      # remove UI elements
      lapply(0:100, function(i) {
        obs <- observeEvent(input[[paste("selb_",i,sep="")]],{
          isolate({
            # output[[paste("div:has(> #","selr_",i,")",sep="")]] <- NULL
            # output[[paste("div:has(> #","sels_",i,")",sep="")]] <- NULL
            # removeUI(selector=paste("div:has(> #","selr_",i,")",sep=""))
            # removeUI(selector=paste("div:has(> #","selb_",i,")",sep=""))
            # removeUI(selector=paste("div:has(> #","selt_",i,")",sep=""))
            print(paste("Remove sellall_",i))
            removeUI(selector=paste("#","selall_",i,sep=""),immediate=T)
            if (sum(Comps$ind == i) > 0) {
              Comps$num <- Comps$num - 1
              Comps$ind <- Comps$ind[-which(Comps$ind == i)]
            }
          })
        })

      })


      if(ncol(dat) == NumReps*NumCond) {
        updateCollapse(session,"Input",open="Statistical tests")
      } else {
        updateCollapse(session,"Input",close="Statistical tests")
      }

      ## Preview of input table

      isolate({
        output$input_stats <- renderText({
          print("table calc")
          allComps <- NULL
          for(cmp in Comps$ind) {
            if (!is.null(input[[paste("selr_",cmp,sep="")]]) & !is.null(input[[paste("sels_",cmp,sep="")]]))
              allComps <- rbind(allComps, c(input[[paste("selr_",cmp,sep="")]], input[[paste("sels_",cmp,sep="")]]))
          }
          allComps <- unique(allComps)
          allComps <- allComps[allComps[,1,drop=F] != allComps[,2,drop=F], , drop=F]
          compNames <- NULL
          ncomps <- nrow(allComps)

          if(!is.null(allComps)) {
            valComps <- matrix(NA,nrow=ncomps, ncol=ncol(allComps))
            for (i in 1:length(allComps)) valComps[i] <- as.numeric(sub("C","",allComps[i]))
            RR <- matrix(NA,ncol = ncomps*NumReps, nrow=2)
            for (j in 1:ncomps) {
              compCond <- valComps[j,2]
              refCond <- valComps[j,1]
              RR[1,seq(j,ncomps*NumReps,ncomps)] <- seq(compCond,NumCond*NumReps,NumCond)
              RR[2,seq(j,ncomps*NumReps,ncomps)] <- seq(refCond,NumCond*NumReps,NumCond)
            }
            Comps$RR <- RR

            compNames <- paste(allComps[,2],"vs",allComps[,1],sep="_")
            Comps$compNames <- compNames
            Comps$num <- nrow(allComps)
            Comps$allComps <- allComps
          }

          if(ncol(dat) == input$NumReps*input$NumCond) {
            updateCollapse(session,"Input",open = "Statistical testing")
          } else {
            updateCollapse(session,"Input",close = "Statistical testing")
          }

          paste(ifelse(mode(as.matrix(dat))!="numeric","<b>Wrong file format
                       /setup</b></br>",""),
                ifelse(ndatcol != NumReps*NumCond,"<b>Column number doesn't fit
                       with number of replicates and conditions!</b><br/>",""),
                "Number of features: ",nrow(dat),
                "<br/>Number of data columns in file:", ndatcol,
                "<br/>Percentage of missing values:",
                round(sum(is.na(dat))/nrow(dat)/ncol(dat)*100,digits = 2),"<br/>",
                paste("<i>Condition ",1:NumCond,":</i>", sapply(1:NumCond, function(x)
                  paste(colnames(dat)[(0:(NumReps-1))*NumCond+x],collapse=", ")),"<br/>",collapse="")
          )
        })

      })

      ## Put the data into a SummarizedExperiment object
      quantDataMatrix <- as.matrix(dat)
      # Create the SummarizedExperiment object
      fulldata <- SummarizedExperiment(assays = list(quant = quantDataMatrix))
      if (NumCond * NumReps == ncol(dat)) {
        sampleMetadata <- data.frame(Condition = rep(paste0("C", 1:NumCond), NumReps),
                                     Replicate = rep(1:NumReps, each=NumCond))
        fulldata <- SummarizedExperiment(assays = list(quant = quantDataMatrix),
                                         colData = sampleMetadata)
      }

      if (!is.null(addInfo))
        rowData(fulldata) <- data.frame(addInfo)
      # Adding metadata
      metadata(fulldata) <- list(
        NumReps = NumReps,
        NumCond = NumCond
      )

      storeMissBayesExperiment(fulldata)
      currse(fulldata)
      currdata(dat)

      # Arrange table header
      sketch = htmltools::withTags(table(
        class = 'display',
        thead(
          tr(
            th('',style="text-align: center;"),
            if(!is.null(addInfo))
              th(colspan = ncol(addInfo), 'Metadata',style="text-align: center;border-left:thin solid;"),
            th(colspan = min(ncol(dat),NumReps*NumCond), 'Quantitative data columns',style="text-align: center;border-left:thin solid;")
          ),
          tr(
            th('',style="text-align: center;"),
            if(!is.null(addInfo))
              th(colspan = ncol(addInfo), '',style="text-align: center;border-left:thin solid;"),
            lapply(paste("C",rep(1:NumCond,NumReps),"Rep",rep(1:NumReps,each=NumCond),sep="_")[1:min(ncol(dat),NumCond*NumReps)],th,style="text-align: center;border-left:thin solid;")
          ),
          tr(
            th('Feature',style="text-align: center;"),
            if(!is.null(addInfo))
              lapply(colnames(addInfo),th,style="text-align: center;border-left:thin solid;"),
            lapply(colnames(dat)[1:min(ncol(dat),NumReps*NumCond)], th,style="text-align: center;border-left:thin solid;")
          )
        )
      ))
      outTable <- NULL
      if (!is.null(addInfo)) outTable <- data.frame(addInfo,dat[,1:min(ncol(dat),NumReps*NumCond)],stringsAsFactors = F)
      else outTable <- dat[,1:min(ncol(dat),NumReps*NumCond)]
      output$stat_table <- DT::renderDataTable(DT::datatable(outTable,
                                                             filter = list(position = 'top', clear = FALSE),colnames = c('model' = 1),
                                                             options = list(scrollX = TRUE,dom = 'Blfrtip',
                                                                            columnDefs = list(list(width = '20%', targets = colnames(data))),
                                                                            autoWidth=T),
                                                             class="compact",
                                                             container=sketch))

    }
  })

  observe({
    #dev.control(displaylist="enable")
    input$button
    print(input$button)
    isolate({
      se <- currse()
      dat <- NULL
      if (!is.null(se)) {
        dat <- assay(se)
      }
      if (input$button == currButton)
        return()
      if (!is.null(dat)) {
        print("Run tests")
        currButton <<- input$button
        NumReps <- metadata(se)$NumReps
        NumCond <- metadata(se)$NumCond
        isPaired <- input$is_paired
        allComps <- Comps$allComps

        RR <- Comps$RR
        compNames <- Comps$compNames

        if (ncol(dat) == NumReps*NumCond) {

          withProgress(message="Calculating ...", min=0,max=1, {

            #           output$messages <- renderText("running")
            incProgress(0.1, detail = paste("Running statistical tests"))
            dat [!is.finite(as.matrix(dat))] <- NA
            dat <<- dat
            MAData<-NULL
            # Rearranged dat (reference condition comes first)
            # UData <- NULL
            NumComps <- Comps$num
            if (NumComps > 0) {
              if (isPaired) {
                fulldata <- PolySTest_paired(se, allComps)
              } else {
                fulldata <- PolySTest_unpaired(se, allComps)
              }


              setProgress(0.8, detail = paste("Preparing data"))
              print("Preparing data")

              updateCheckboxGroupInput(session,"selTests",choices = testNames2, selected = "PolySTest")
              updateCheckboxGroupInput(session,"selComps",choices = compNames, selected=compNames[1])
              Qvalue <- as.matrix(rowData(fulldata)[, grep("^FDR", colnames(rowData(fulldata))), drop=F])
              Pvalue <- as.matrix(rowData(fulldata)[, grep("^p_values", colnames(rowData(fulldata))), drop=F])
              LogRatios <- as.matrix(rowData(fulldata)[, grep("^log_ratios", colnames(rowData(fulldata))), drop=F])
              colnames(Qvalue) <- paste("FDR",rep(testNames2,each=NumComps),rep(compNames,length(testNames2)), sep="_")
              FullReg(cbind(rowData(fulldata),assay(fulldata)))

              currse(fulldata)

              # Calculate best fc and qlim combination for all tests but the t-test
              setProgress(0.7, detail = paste("Calculating favorable FDR and fc thresholds"))
              #print(Qvalue[, grep("(^FDR_PolySTest)|(^FDR_limma)|(^FDR_Miss_Test)",colnames(Qvalue)),drop=F])
              tcomb <- FindFCandQlim(Qvalue[, grep("(^FDR_PolySTest)|(^FDR_limma)|(^FDR_Miss_Test)",colnames(Qvalue)),drop=F],
                                     LogRatios)
              setProgress(0.9, detail = paste("Creating figures"))


              # Set fold-change thresholds
              updateSliderInput(session,"fcval1",min=round(min(LogRatios,na.rm=T),1),
                                max=0, value=c(-tcomb[1]))
              updateSliderInput(session,"fcval2",min=0,
                                max=round(max(LogRatios,na.rm=T),1), value=c(tcomb[1]))

              # Set q-value threshold
              updateNumericInput(session,"qval",value=tcomb[2])

              output$table_stats <- renderText(paste("Number selected features:",length(input$stat_table_rows_selected)))

              # Set plot window sizes
              heightSize(max(200, 200 + 20 * length(input$stat_table_rows_selected)))
              session$sendCustomMessage(type = "pval_plot", message = Comps$num * 400)
              session$sendCustomMessage(type = "volc_plot", message = Comps$num * 400)


              # Arrange table header
              sketch = htmltools::withTags(table(
                  class = 'display',
                  thead(
                      # ==================== 1) FIRST HEADER ROW ====================
                      tr(
                          th('', style="text-align: center;"),
                          if (!is.null(addInfo))
                              th(colspan = ncol(addInfo), 'Metadata',
                                 style = "text-align: center; border-left: thin solid;"),
                          
                          th(colspan = NumComps, 'log-ratios',
                             style = "text-align: center; border-left: thin solid;"),
                          
                          # FDR block: 6 tests x NumComps
                          th(colspan = NumComps * NumTests, 'FDRs',
                             style = "text-align: center; border-left: thin solid;"),
                          
                          # p-values block: again 6 tests x NumComps
                          th(colspan = NumComps * NumTests, 'Uncorrected p-values',
                             style = "text-align: center; border-left: thin solid;"),
                          
                          # original data: all columns for each replicate & condition
                          th(colspan = NumCond * NumReps, 'Original data',
                             style = "text-align: center; border-left: thin solid;")
                      ),
                      
                      # ==================== 2) SECOND HEADER ROW ====================
                      tr(
                          th('', style = "text-align: center;"),
                          if (!is.null(addInfo))
                              th(colspan = ncol(addInfo), '',
                                 style = "text-align: center; border-left: thin solid;"),
                          
                          # log-ratios block (no subheading needed, just an empty block)
                          th(colspan = NumComps, '',
                             style = "text-align: center; border-left: thin solid;"),
                          
                          # -- FDR block subdivided by test --
                          # Each test gets NumComps columns
                          th(colspan = NumComps, 'PolySTest',
                             style = "text-align: center; border-left: thin solid; color: #AA3333;"),
                          th(colspan = NumComps, 'limma',
                             style = "text-align: center; border-left: thin solid;"),
                          th(colspan = NumComps, 'Miss test',
                             style = "text-align: center; border-left: thin solid;"),
                          th(colspan = NumComps, 'rank products',
                             style = "text-align: center; border-left: thin solid;"),
                          th(colspan = NumComps, 'permutation test',
                             style = "text-align: center; border-left: thin solid;"),
                          th(colspan = NumComps, 't-test',
                             style = "text-align: center; border-left: thin solid;"),
                          
                          # -- p-values block, also subdivided by test --
                          th(colspan = NumComps, 'limma',
                             style = "text-align: center; border-left: thin solid;"),
                          th(colspan = NumComps, 'Miss test',
                             style = "text-align: center; border-left: thin solid;"),
                          th(colspan = NumComps, 'rank products',
                             style = "text-align: center; border-left: thin solid;"),
                          th(colspan = NumComps, 'permutation test',
                             style = "text-align: center; border-left: thin solid;"),
                          th(colspan = NumComps, 't-test',
                             style = "text-align: center; border-left: thin solid;"),
                          
                          # original data block (just a single chunk):
                          # Original data grouped by condition: each condition has NumReps columns
                          # For example, if NumCond=4 => we create 4 blocks
                          lapply(seq_len(NumReps), function(cond_i) {
                              th(colspan = NumCond,
                                 paste0("Replicate ", cond_i),
                                 style = "text-align: center; border-left: thin solid;")
                          })
                      ),
                      
                      # ==================== 3) THIRD HEADER ROW ====================
                      tr(
                          # Feature column
                          th('Feature', style="text-align: center;"),
                          
                          # If there's metadata, label each column
                          if (!is.null(addInfo)) {
                              lapply(colnames(addInfo), function(metaCol) {
                                  th(metaCol, style = "text-align: center; border-left: thin solid;")
                              })
                          },
                          
                          # log-ratios -> one column per comparison
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          
                          # FDR block -> 6 tests, each having NumComps columns
                          # PolySTest
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          # limma
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          # Miss test
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          # rank products
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          # permutation test
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          # t-test
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          
                          # p-value block -> 6 tests, each with NumComps columns
                          # limma
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          # Miss test
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          # rank products
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          # permutation test
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          # t-test
                          lapply(compNames, function(cn) {
                              th(cn, style = "text-align: center; border-left: thin solid;")
                          }),
                          
                          # original data -> each column of the final numeric matrix 
                          # or simply replicate it if you prefer to label them e.g. C1R1, C1R2, ...
                          # original data => label each of the columns in dat
                          # Each condition has NumReps columns, so we do something like colnames(dat)[i]
                          lapply(seq_len(NumCond * NumReps), function(i) {
                              th(colnames(dat)[i], style = "text-align: center; border-left: thin solid;")
                          })                      )
                  )
              ))
              output$stat_table <- DT::renderDataTable({
                FullReg(as.data.frame(FullReg()))
                DT::datatable(as.data.frame(FullReg()),
                              filter = list(position = 'top', clear = FALSE),colnames = c('feature' = 1),
                              options = list(scrollX = TRUE,dom = 'Blfrtip',
                                             columnDefs = list(list(width = '20%', targets = colnames(FullReg()))),
                                             autoWidth=T,lengthMenu = c(5, 10, 50,100),
                                             buttons = list('colvis', 'copy', 'print')),
                              extensions=c("Buttons","FixedColumns"),class="compact",
                              container=sketch) %>%
                  formatSignif(grep("log_ratios",colnames(FullReg()),value=T),digits=2) %>%
                  formatSignif(grep("FDR",colnames(FullReg()),value=T),digits=2)

              })
              proxy <<- dataTableProxy('stat_table')

              observeEvent(input$resetSelection, {
                proxy %>% DT::selectRows(NULL)
              })

              observeEvent(input$allPageSelection, {
                proxy %>% DT::selectRows(NULL)
                proxy %>% DT::selectRows(input$stat_table_rows_current)
              })

              observeEvent(input$allSelection, {
                proxy %>% DT::selectRows(NULL)
                proxy %>% DT::selectRows(input$stat_table_rows_all)
              })

              observeEvent(input$plotregdistr_click, {
                print(input$plotregdistr_click$x)
                print(input$plotregdistr_click$y)

              })

              incProgress(0.9, detail = paste("Plotting first results"))

              print("Preparing data done")

              ## Plotting DRFs vs q-value thresholds + volcano plots + p-val vs q-vals
            }
          })
        }
      }
    })


  })

  ## Delay reaction to selecting rows in data table
  triggerUpdate <- debounce(reactive(list(input$stat_table_rows_selected,
                                          input$resetSelection,
                                          input$allSelection,
                                          input$allPageSelection,
                                          input$selComps,
                                          input$selTests)

  ),1000)


  observeEvent(input$allLimsSelection, {
    fulldata <- currse()
    if(!is.null(fulldata) & !is.null(FullReg())) {
      print("allLimsSelection started")
      selCols <- paste("FDR",apply(expand.grid(input$selTests, input$selComps), 1, paste, collapse="_"), sep="_")
      fclim <- c(input$fcval1, input$fcval2)
      NumComps <- Comps$num
      rdat <- rowData(fulldata)
      FCRegs <- PolySTest:::filterFC(rdat, NumTests, NumComps, fclim)
      selFeat <- which(rowSums(FCRegs[,which(colnames(FCRegs) %in% selCols),drop=F]<input$qval)>0)
      proxy %>% DT::selectRows(NULL)
      if (length(selFeat) > 0)
        proxy %>% DT::selectRows(as.numeric(selFeat))
      print("allLimsSelection finished")
    }
  })

  # volcano plots
  output$plotvolc <- renderPlot({
    triggerUpdate()
    if(!is.null(FullReg())) {
      fulldata <- currse()
      compNames <- Comps$compNames
      input$button
      input$stat_table
      print("plot volcano plots")
      sel_prots <- triggerUpdate()[[1]]
      qlim <- input$qval
      fclim <- c(input$fcval1, input$fcval2)
      plotVolcano(fulldata, compNames, testNames2, sel_prots, qlim, fclim)
      output$downloadVolcanoPdf <- downloadHandler(
        filename = function() {
          paste("VolcanoPlots", Sys.Date(), ".pdf", sep="");
        },
        content = function(file) {
          pdf(file,height=4*Comps$num,width=20)
          plotVolcano(fulldata, compNames, testNames2, sel_prots, qlim, fclim)
          dev.off()
        }
      )
    }
  })

  output$plotexpression <- renderPlot({
    triggerUpdate()
    fulldata <- currse()
    if(!is.null(fulldata) & !is.null(FullReg())) {
      compNames <- Comps$compNames
      print("plot expressions")
      input$button
      input$stat_table
      input$profiles_scale

      sel_prots <- triggerUpdate()[[1]]
      qlim <- input$qval
      fclim <- c(input$fcval1, input$fcval2)
      if (length(sel_prots)> 0) {
        withProgress(message="Creating expression profiles ...", min=0,max=1, {
          setProgress(0.5)

#          par(mfrow=c(1,3))
          plotExpression(fulldata, compNames, testNames2, sel_prots, input$profiles_scale, qlim, fclim)

          output$downloadExprPdf <- downloadHandler(
            filename = function() {
              paste("SelExpressionProfiles", Sys.Date(), ".pdf", sep="");
            },
            content = function(file) {
              pdf(file,height=8,width=25)
              par(mfrow=c(1,3))
              plotExpression(fulldata, compNames, testNames2, selProts, input$profiles_scale, qlim, fclim)
              dev.off()

            })
        })
      }
    }
  },height=400)

  output$plotheatmap <- renderPlotly({
    triggerUpdate()
    fulldata <- currse()
    if(!is.null(fulldata) & !is.null(FullReg())) {
      compNames <- Comps$compNames
      NumComps <- Comps$num

      print("Plot heatmap")
      input$button
      input$stat_table
      input$heatmap_scale
      sel_prots <- triggerUpdate()[[1]]
      qlim <- input$qval
      fclim <- c(input$fcval, input$fcval2)
      isolate({
        p <- plotHeatmaply(fulldata, sel_prots = sel_prots, heatmap_scale = ifelse(input$heatmap_scale, "row", "none"))
      })
      output$downloadHeatmapPdf <- downloadHandler(
        filename = function() {
          paste("Heatmap", Sys.Date(), ".pdf", sep="");
        },
        content = function(file) {
          plotHeatmaply(fulldata, sel_prots = sel_prots, heatmap_scale = input$heatmap_scale, file=file)
        })
      p
    }
  })#,height=800)

  output$plotregdistr <- renderPlot({
    triggerUpdate()
    proxy
    fulldata <- currse()
    if(!is.null(fulldata) & !is.null(FullReg())) {
      compNames <- Comps$compNames
      NumComps <- length(compNames)
      NumTests <- length(testNames2)

      print("Plot q-value numbers")
      qlim <- input$qval
      fclim <- c(input$fcval1, input$fcval2)
      input$button
      isolate({
        print(plotUpset(fulldata, qlim, fclim))
        output$downloadUpSetPdf <- downloadHandler(
          filename = function() {
            paste("UpSetProfiles", Sys.Date(), ".pdf", sep="");
          },
          content = function(file) {
            pdf(file,height=8,width=8)
            print(plotUpset(fulldata, qlim, fclim))
            dev.off()
          })
      })
    }

  }, height=400)

  output$plotreg <- renderPlot({
    fulldata <- currse()
    triggerUpdate()

    if(!is.null(fulldata) & !is.null(FullReg())) {

      print("Plot q-value number")
      qlim <- input$qval
      fclim <- c(input$fcval1, input$fcval2)
      input$button
      plotRegNumber(fulldata, Comps$compNames, testNames2, qlim, fclim)
      output$downloadRegDistrPdf <- downloadHandler(
        filename = function() {
          paste("RegDistrPlots", Sys.Date(), ".pdf", sep="");
        },
        content = function(file) {
          pdf(file,height=8,width=8)
          plotRegNumber(fulldata, Comps$compNames, testNames2, qlim, fclim)
          dev.off()
        })
    }

  },height=400)

  output$downloadData <- downloadHandler(
    filename = function() {
      paste("Results", Sys.Date(), ".csv", sep="");
    },
    content = function(file) {
      fulldata <- currse()
      if(!is.null(fulldata) & !is.null(FullReg())) {
        write.csv(cbind(rowData(fulldata), assay(fulldata)), file)
      } else {
        showNotification(
          "Warning: No results yet. Please ensure all required fields are filled and
          the analysis is done.",
          type = "warning", # Notification type: "default", "message", "warning", or "error"
          duration = 5 # How long to show the notification, in seconds
        )
      }
    })

  # Send data back to calling OmicsQ
  observeEvent(input$retrieve_output, isolate({
    #print(input$retrieve_output)
    # make table in right format
      fulldata <- currse()
    if (input$retrieve_output == "Get data" & !is.null(fulldata) & !is.null(FullReg())) {
      print("Sending data back")
      version <- installed.packages()["PolySTest","Version"]
      fulldata <- currse()
      outdata <- as.data.frame(rowData(fulldata))
      print(head(outdata, 1))
      BackMessage <- toJSON(list(expr_matrix=as.list(outdata), version = version))
      js$send_results(dat=BackMessage)
    }
  }))

  output$plotpval <- renderPlot({
    proxy
    if(!is.null(FullReg())) {
      print("plotting pvalue distributions")
      fulldata <- currse()
      compNames <- Comps$compNames
      output$downloadPvalueDistrPdf <- downloadHandler(
        filename = function() {
          paste("PvalueDistrPlots", Sys.Date(), ".pdf", sep="");
        },
        content = function(file) {
          pdf(file,height=4*Comps$num,width=20)
          plotPvalueDistr(fulldata, compNames, testNames)
          dev.off()
        }
      )
      plotPvalueDistr(fulldata, compNames, testNames)
    }
  })


})
