test_that("classify_kinase_motif identifies CDK motifs", {
  expect_equal(classify_kinase_motif("QGWRETSPTRGEP"), "CDK (S/T-P)")
  expect_equal(classify_kinase_motif("PSAGTISPTSSLE"), "CDK (S/T-P)")
})

test_that("classify_kinase_motif identifies MAPK motifs", {
  expect_equal(classify_kinase_motif("XXXXPXSPPXXXX"), "MAPK (P-x-S/T-P)")
})

test_that("classify_kinase_motif identifies CK2 motifs", {
  expect_equal(classify_kinase_motif("DDGTNDSDLEKGA"), "CK2 (S/T-D/E)")
})

test_that("classify_kinase_motif identifies PKA motifs", {
  # PKA needs R/K at -3 and -2 (Kemptide-like LRRAS)
  expect_equal(classify_kinase_motif("GPARRASFEVEEI"), "PKA (R-R/K-x-S/T)")
  # K at -2, R at -1, L at -3: only the -2 basophilic rule applies
  expect_equal(classify_kinase_motif("GPALKRSFEVEEI"), "Basophilic (R/K-x-S/T)")
})

test_that("classify_kinase_motif identifies ATM/ATR motifs", {
  expect_equal(classify_kinase_motif("XXXXXXSQXXXXX"), "ATM/ATR (S/T-Q)")
})

test_that("classify_kinase_motif handles NA and short input", {
  expect_equal(classify_kinase_motif(NA), "Unclassifiable")
  expect_equal(classify_kinase_motif("SHORT"), "Unclassifiable")
})

test_that("classify_kinase_family groups correctly", {
  expect_equal(classify_kinase_family("CDK (S/T-P)"), "Proline-directed (CDK/MAPK)")
  expect_equal(classify_kinase_family("CK2 (S/T-D/E)"), "Acidophilic (CK2)")
  expect_equal(classify_kinase_family("PKA (R-R/K-x-S/T)"), "Basophilic (PKA/CAMK/Aurora)")
})

test_that("score_kinase_motifs returns scores for all kinases", {
  result <- score_kinase_motifs("QGWRETSPTRGEP")
  expect_true(is.data.frame(result))
  expect_true("CDK" %in% result$kinase)
  expect_true("CK2" %in% result$kinase)
  expect_equal(nrow(result), 7)
  expect_setequal(result$kinase, c("CDK", "CK2", "PKA", "CK1", "GSK3", "Aurora", "ATM"))
  # CDK should score highest for S-P motif
  expect_true(result$score[result$kinase == "CDK"] > result$score[result$kinase == "CK2"])
})

test_that("score_kinase_motifs handles NA", {
  result <- score_kinase_motifs(NA)
  expect_true(all(is.na(result$score)))
})

test_that("batch classification works on test data", {
  test_file <- system.file("extdata", "test_phosphosites.csv", package = "phosphositeMapper")
  if (file.exists(test_file)) {
    data <- read.csv(test_file)
    motifs <- data$Motif_1[!is.na(data$Motif_1)]
    classes <- sapply(motifs, classify_kinase_motif)
    expect_true(length(classes) == length(motifs))
    expect_true(all(classes != ""))
  }
})
