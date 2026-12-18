test_that("find_peptide_in_sequence finds exact match", {
  protein <- "MSTARTQGWRETSPTRGEPENDQRSTOP"
  # Peptide starts at residue 7, so its centre (the S) is residue 13
  result <- find_peptide_in_sequence(protein, "QGWRETSPTRGEP", 10)
  expect_true(result$found)
  expect_equal(result$peptide_start, 7)
  expect_equal(result$phosphosite_pos, 13)
  expect_equal(substr(protein, 13, 13), "S")
})

test_that("find_peptide_in_sequence handles missing peptide", {
  protein <- "MSTARTENDSTOP"
  result <- find_peptide_in_sequence(protein, "NOTHERE", 5)
  expect_false(result$found)
})

test_that("fetch_uniprot_fasta returns sequence", {
  skip_on_cran()
  skip_if_offline()
  seq <- fetch_uniprot_fasta("P04637")  # human p53
  expect_true(!is.na(seq))
  expect_true(nchar(seq) > 300)
  expect_true(startsWith(seq, "M"))
})
