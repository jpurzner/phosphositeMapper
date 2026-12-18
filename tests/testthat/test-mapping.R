test_that("mapProteinToGenomic maps a mouse site through EnsDb (mm10)", {
  skip_if_not_installed("EnsDb.Mmusculus.v79")
  skip_if_not_installed("BSgenome.Mmusculus.UCSC.mm10")
  r <- suppressMessages(mapProteinToGenomic(
    "Q9QYR6", 1634, peptide_sequence = "QGWRETSPTRGEP", genome_version = "mm10"
  ))
  expect_true(r$peptide_match)
  expect_equal(r$translated_sequence, "QGWRETSPTRGEP")
  codon <- r$phosphosite_codon_coordinates
  expect_equal(as.character(GenomicRanges::seqnames(codon)), "chr2")
  expect_equal(GenomicRanges::width(codon), 3L)
})

test_that("mm39 needs a user-supplied EnsDb", {
  skip_if_not_installed("BSgenome.Mmusculus.UCSC.mm39")
  expect_error(
    suppressMessages(mapProteinToGenomic("Q9QYR6", 1634, genome_version = "mm39")),
    "edb"
  )
})

test_that("unknown genome versions are rejected", {
  expect_error(mapProteinToGenomic("Q9QYR6", 1634, genome_version = "xx1"),
               "Unsupported genome version")
})
