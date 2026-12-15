# Offline regression tests on saved EBI Proteins API responses (GRCm39).
#
# EBI reports, for each annotated modified residue, the genomic location
# of its codon. Those coordinates are independent of this package, so they
# are used as the expected values: the codon walk must reproduce every one,
# including codons split by an intron. On the 851 proteins these fixtures
# were drawn from, the walk reproduced 11,861/11,861 annotated residues;
# the per-exon interpolation used before 0.2.0 got 53%.

fixture <- function(acc) test_path("fixtures", "ebi", paste0(acc, ".json"))

ebi_features <- function(acc) {
  j <- jsonlite::fromJSON(fixture(acc), simplifyVector = FALSE)
  f <- j$gnCoordinate[[1]]$feature
  data.frame(
    pos = vapply(f, function(x) x$location$position$position, numeric(1)),
    begin = vapply(f, function(x) x$genomeLocation$begin$position, numeric(1)),
    end = vapply(f, function(x) x$genomeLocation$end$position, numeric(1))
  )
}

test_that("parse_ebi_coordinates reads a saved response", {
  e <- parse_ebi_coordinates(fixture("A2A7S8"))
  expect_true(e$success)
  expect_equal(e$chromosome, "chr4")
  expect_equal(e$strand, "-")
  expect_equal(e$assembly, "GRCm39")
  expect_equal(e$ensembl_transcript_id, "ENSMUST00000106051")
  expect_true(e$record_matches_sequence)
  expect_true(ebi_phase_consistent(e))
  # same result from JSON text
  txt <- paste(readLines(fixture("A2A7S8"), warn = FALSE), collapse = "")
  expect_equal(parse_ebi_coordinates(txt)$exons, e$exons)
})

for (acc in c("A2A7S8", "O35526", "P97440")) {
  test_that(paste("codon walk reproduces EBI residue coordinates for", acc), {
    e <- parse_ebi_coordinates(fixture(acc))
    f <- ebi_features(acc)
    expect_gt(nrow(f), 0)
    cp <- codon_genomic_positions(f$pos, e$exons$genome_start,
                                  e$exons$genome_end, e$strand)
    expect_equal(unname(cp[, 1]), as.integer(f$begin))
    expect_equal(unname(cp[, 3]), as.integer(f$end))
  })
}

test_that("split codons are reported as split (plus and minus strand)", {
  for (acc in c("O35526", "P97440")) {
    e <- parse_ebi_coordinates(fixture(acc))
    f <- ebi_features(acc)
    f <- f[abs(f$end - f$begin) != 2, ]
    expect_gt(nrow(f), 0)
    for (i in seq_len(nrow(f))) {
      m <- map_protein_pos_to_genome(f$pos[i], e)
      expect_true(m$codon_split)
      expect_equal(m$codon_nt_pos[c(1, 3)], as.integer(c(f$begin[i], f$end[i])))
      expect_equal(nrow(m$segments), 2)
    }
  }
})

test_that("A2A7S8 S402 maps to the codon EBI reports (was 1 nt off before 0.2.0)", {
  e <- parse_ebi_coordinates(fixture("A2A7S8"))
  m <- map_protein_pos_to_genome(402, e)
  expect_equal(m$codon_nt_pos, c(129117423L, 129117422L, 129117421L))
  expect_false(m$codon_split)
  expect_true(m$sequence_consistent)
})

test_that("records for another isoform than the UniProt sequence are flagged", {
  e <- parse_ebi_coordinates(fixture("D2EAC2"))
  expect_true(e$success)
  expect_false(e$record_matches_sequence)
  m <- map_protein_pos_to_genome(10, e)
  expect_false(m$sequence_consistent)
})

test_that("codons back-translate to the expected residues (needs mm39 BSgenome)", {
  skip_if_not_installed("BSgenome.Mmusculus.UCSC.mm39")
  genome <- BSgenome.Mmusculus.UCSC.mm39::BSgenome.Mmusculus.UCSC.mm39
  e <- parse_ebi_coordinates(fixture("A2A7S8"))
  f <- ebi_features("A2A7S8")
  cp <- codon_genomic_positions(f$pos, e$exons$genome_start,
                                e$exons$genome_end, e$strand)
  aa <- vapply(seq_len(nrow(cp)), function(i) {
    gr <- GenomicRanges::GRanges(e$chromosome, IRanges::IRanges(cp[i, ], width = 1),
                                 strand = e$strand)
    dna <- paste(as.character(Biostrings::getSeq(genome, gr)), collapse = "")
    as.character(Biostrings::translate(Biostrings::DNAString(dna)))
  }, character(1))
  expect_equal(aa, substring(e$sequence, f$pos, f$pos))
})

# GENCODE vM38 CDS and translations of Nhsl3 (ENSMUSG00000050390), mm39
gencode <- function() readRDS(test_path("fixtures", "gencode_vM38_ENSMUSG00000050390.rds"))

test_that("map_codon_to_transcripts lists the Nhsl3 isoforms of S402", {
  g <- gencode()
  res <- map_codon_to_transcripts("chr4", c(129117423, 129117422, 129117421),
                                  "-", g$cds)
  expect_setequal(res$tx_id, c("ENSMUST00000106051", "ENSMUST00000097873",
                               "ENSMUST00000052602"))
  expect_true(all(res$frame == 0))
  expect_equal(res$residue_pos[res$tx_id == "ENSMUST00000106051"], 402L)
  expect_equal(res$residue_pos[res$tx_id == "ENSMUST00000097873"], 414L)
  expect_equal(res$residue_pos[res$tx_id == "ENSMUST00000052602"], 459L)
  # the residue number in each isoform points at the same amino acid
  for (i in seq_len(nrow(res))) {
    expect_equal(substr(g$translations[[res$tx_id[i]]], res$residue_pos[i], res$residue_pos[i]), "S")
  }
})

test_that("rescue_by_gencode_window places sites through the GTF CDS", {
  g <- gencode()
  e <- parse_ebi_coordinates(fixture("A2A7S8"))
  f <- ebi_features("A2A7S8")
  f <- f[substring(e$sequence, f$pos, f$pos) %in% c("S", "T", "Y"), ]
  sites <- data.frame(uniprot_id = "A2A7S8", aa_position = f$pos,
                      residue = substring(e$sequence, f$pos, f$pos))
  res <- rescue_by_gencode_window(sites, c(A2A7S8 = e$sequence),
                                  g$translations, g$cds)
  expect_true(all(res$outcome == "rescued"))
  first_nt <- as.integer(sub(",.*", "", res$codon_nt_pos))
  expect_equal(first_nt, as.integer(f$begin))
  expect_equal(res$gene_name[1], "Nhsl3")
})

test_that("rescue_by_gencode_window flags windows that hit two loci", {
  g <- gencode()
  e <- parse_ebi_coordinates(fixture("A2A7S8"))
  # a decoy transcript with the same translation on another chromosome
  decoy <- GenomicRanges::shift(g$cds[["ENSMUST00000106051"]], 1e6)
  GenomeInfoDb::seqlevels(decoy) <- "chr5"
  cds2 <- suppressWarnings(c(g$cds, GenomicRanges::GRangesList(DECOY = decoy)))
  S4Vectors::mcols(cds2)$gene_id <- c(S4Vectors::mcols(g$cds)$gene_id, "DECOYGENE")
  tl2 <- c(g$translations, DECOY = g$translations[["ENSMUST00000106051"]])
  attr(tl2, "gene_name") <- c(attr(g$translations, "gene_name"), "Decoy")
  sites <- data.frame(uniprot_id = "A2A7S8", aa_position = 402, residue = "S")
  res <- rescue_by_gencode_window(sites, c(A2A7S8 = e$sequence), tl2, cds2)
  expect_equal(res$outcome, "ambiguous_window")
  expect_equal(res$n_loci, 2L)
  # a gene symbol breaks the tie
  sites$gene <- "Nhsl3"
  res2 <- rescue_by_gencode_window(sites, c(A2A7S8 = e$sequence), tl2, cds2)
  expect_equal(res2$outcome, "rescued")
  expect_equal(res2$chromosome, "chr4")
  expect_equal(res2$n_loci, 2L)
})

test_that("rescue_by_gencode_window reports why a site was not placed", {
  g <- gencode()
  e <- parse_ebi_coordinates(fixture("A2A7S8"))
  sites <- data.frame(uniprot_id = c("A2A7S8", "MISSING", "A2A7S8", "A2A7S8"),
                      aa_position = c(402, 10, 5000, 401),
                      residue = c("S", "S", "S", "S"))
  res <- rescue_by_gencode_window(sites, c(A2A7S8 = e$sequence), g$translations, g$cds)
  expect_equal(res$outcome, c("rescued", "no_sequence", "out_of_range", "residue_mismatch"))
})
