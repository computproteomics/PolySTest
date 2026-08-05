test_that("overall test of full workflow", {
  library(SummarizedExperiment)
  # package raw data file
  filename <- system.file("extdata", "LiverAllProteins.csv", package = "PolySTest")
  NumReps <- 3
  NumCond <- 4
  isPaired <- TRUE

  ## Read file
  dat <- read.csv(filename, row.names=1, stringsAsFactors = F)

  ## Reduce to first 200
  dat <- dat[1:200,]

  sampleMetadata <- data.frame(Condition = rep(paste("Condition", 1:NumCond), NumReps),
                               Replicate = rep(1:NumReps, each=NumCond))

  # Create the SummarizedExperiment object
  fulldata <- SummarizedExperiment(assays = list(quant = dat),
                                   colData = sampleMetadata)
  # Adding metadata
  metadata(fulldata) <- list(
    NumReps = NumReps,
    NumCond = NumCond
  )

  # Access the assay data
  dat <- assay(fulldata, "quant")

  # Normalize
  dat <- t(t(dat) -
             colMedians(as.matrix(dat), na.rm = TRUE))

  # Update the assay data in 'fulldata'
  assay(fulldata, "quant") <- dat

  ####### Defining conditions from names
  fulldata <- PolySTest:::update_conditions_with_lcs(fulldata)
  conditions <- unique(colData(fulldata)$Condition)

  ####### Defining comparison for statistical tests
  FullReg <- allComps <- NULL

  allComps <- PolySTest:::create_pairwise_comparisons(conditions, 2)

  paired_input <- fulldata
  unpaired_input <- fulldata
  result_name <- "FDR_PolySTest_HF.Rep._vs_TTA.Rep."

  # Run paired tests
  paired_result <- PolySTest_paired(paired_input, allComps)
  paired_row_data <- rowData(paired_result)

  expect_identical(anyDuplicated(colnames(paired_row_data)), 0L)
  expect_identical(sum(colnames(paired_row_data) == result_name), 1L)
  paired_DRFs <- paired_row_data[, result_name] < 0.01
  expect_equal(sum(paired_DRFs), 23)
  expect_match(rownames(paired_row_data)[4], "A7VJC2")

  # Run unpaired tests
  # The previous chained call masked the true unpaired count behind a
  # duplicate result-column name from the preceding paired analysis.
  unpaired_result <- PolySTest_unpaired(unpaired_input, allComps)
  unpaired_row_data <- rowData(unpaired_result)

  expect_identical(anyDuplicated(colnames(unpaired_row_data)), 0L)
  expect_identical(sum(colnames(unpaired_row_data) == result_name), 1L)
  unpaired_DRFs <- unpaired_row_data[, result_name] < 0.01
  expect_equal(sum(unpaired_DRFs), 34)
  expect_match(rownames(unpaired_row_data)[4], "A7VJC2")


})

