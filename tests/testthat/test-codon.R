# Synthetic transcripts with exons that start part-way through a codon.
#
# Plus strand, CDS segments 101-110 (10 nt), 201-220 (20 nt), 301-330 (30 nt):
#   residue 1 = 101,102,103
#   residue 4 = 110 | 201,202   (split by the intron)
#   residue 5 = 203,204,205     (exon 2 starts at phase 2, so the old
#                                exon_start + 3 * offset rule gave 204-206)
plus_start <- c(101, 201, 301)
plus_end <- c(110, 220, 330)

# Minus strand, CDS segments 1000-991 and 500-481 (EBI lists begin > end)
minus_start <- c(1000, 500)
minus_end <- c(991, 481)

test_that("codon positions walk the CDS in transcript order (plus strand)", {
  cp <- codon_genomic_positions(c(1, 3, 4, 5), plus_start, plus_end, "+")
  expect_equal(unname(cp[1, ]), c(101L, 102L, 103L))
  expect_equal(unname(cp[2, ]), c(107L, 108L, 109L))
  expect_equal(unname(cp[3, ]), c(110L, 201L, 202L))
  expect_equal(unname(cp[4, ]), c(203L, 204L, 205L))
})

test_that("codon positions are exact on the minus strand, including split codons", {
  cp <- codon_genomic_positions(c(1, 4, 5), minus_start, minus_end, "-")
  expect_equal(unname(cp[1, ]), c(1000L, 999L, 998L))
  expect_equal(unname(cp[2, ]), c(991L, 500L, 499L))
  expect_equal(unname(cp[3, ]), c(498L, 497L, 496L))
  # segment order in the input does not matter
  cp2 <- codon_genomic_positions(5, rev(minus_start), rev(minus_end), "-")
  expect_equal(unname(cp2[1, ]), c(498L, 497L, 496L))
})

test_that("first_phase skips an incomplete 5' codon", {
  cp <- codon_genomic_positions(1, plus_start, plus_end, "+", first_phase = 1)
  expect_equal(unname(cp[1, ]), c(102L, 103L, 104L))
})

test_that("residues outside the CDS give NA", {
  cp <- codon_genomic_positions(c(0, 21, 100), plus_start, plus_end, "+")
  expect_true(all(is.na(cp)))
})

test_that("residue_range_segments returns one piece per exon", {
  seg <- residue_range_segments(3, 5, plus_start, plus_end, "+")
  expect_equal(seg$start, c(107L, 201L))
  expect_equal(seg$end, c(110L, 205L))
  expect_equal(seg$exon_rank, 1:2)
  expect_equal(seg$cds_nt_start, c(7L, 11L))
  expect_equal(seg$cds_nt_end, c(10L, 15L))
})

ebi_like <- function(strand = "+") {
  if (strand == "+") {
    ex <- data.frame(protein_start = c(1, 4, 11), protein_end = c(4, 10, 20),
                     genome_start = plus_start, genome_end = plus_end,
                     exon_id = c("E1", "E2", "E3"))
  } else {
    ex <- data.frame(protein_start = c(1, 4), protein_end = c(4, 10),
                     genome_start = minus_start, genome_end = minus_end,
                     exon_id = c("E1", "E2"))
  }
  list(success = TRUE, chromosome = "chrT", strand = strand, assembly = "test",
       ensembl_gene_id = "G", ensembl_transcript_id = "T",
       ensembl_translation_id = "P", exons = ex)
}

test_that("map_protein_pos_to_genome is phase-aware (regression for < 0.2.0)", {
  m <- map_protein_pos_to_genome(5, ebi_like("+"))
  expect_equal(m$codon_nt_pos, c(203L, 204L, 205L))
  expect_false(m$codon_split)
  expect_equal(m$segments$start, 203L)
  expect_equal(m$segments$end, 205L)
  expect_true(m$phase_consistent)

  split <- map_protein_pos_to_genome(4, ebi_like("-"))
  expect_true(split$codon_split)
  expect_equal(split$codon_nt_pos, c(991L, 500L, 499L))
  expect_equal(nrow(split$segments), 2)
  expect_equal(split$segments$exon_id, c("E1", "E2"))
})

test_that("map_protein_pos_to_genome maps a peptide region", {
  m <- map_protein_pos_to_genome(5, ebi_like("+"), region_length = 3,
                                 protein_start = 3)
  expect_equal(m$segments$start, c(107L, 201L))
  expect_equal(m$segments$end, c(110L, 205L))
  expect_equal(m$codon_nt_pos, c(203L, 204L, 205L))
})

test_that("ebi_phase_consistent flags records that disagree with first_phase", {
  e <- ebi_like("+")
  expect_true(ebi_phase_consistent(e))
  expect_false(ebi_phase_consistent(e, first_phase = 1))
})

make_cds <- function() {
  gr <- function(s, e, strand = "+", phase = 0L) {
    GenomicRanges::GRanges("chrT", IRanges::IRanges(s, e), strand = strand,
                           exon_rank = seq_along(s), cds_phase = c(phase, rep(NA, length(s) - 1)))
  }
  grl <- GenomicRanges::GRangesList(
    txA = gr(plus_start, plus_end),
    txB = gr(c(101, 301), c(110, 330)),   # skips exon 2: residue numbers shift
    txC = gr(c(203, 301), c(220, 330)),   # starts inside exon 2 in another frame
    txD = gr(c(991, 481), c(1000, 500), strand = "-")
  )
  S4Vectors::mcols(grl)$gene_id <- c("G1", "G1", "G1", "G2")
  grl
}

test_that("map_codon_to_transcripts lists isoforms with their residue numbers", {
  cds <- make_cds()
  # residue 8 of txA: CDS nt 22-24 = 212-214
  res <- map_codon_to_transcripts("chrT", c(212, 213, 214), "+", cds)
  expect_setequal(res$tx_id, c("txA", "txC"))
  a <- res[res$tx_id == "txA", ]
  expect_equal(a$residue_pos, 8L)
  expect_equal(a$frame, 0L)
  expect_equal(a$cds_nt_start, 22L)
  expect_equal(a$gene_id, "G1")
  cc <- res[res$tx_id == "txC", ]
  expect_equal(cc$cds_nt_start, 10L)
  expect_equal(cc$frame, 0L)
  expect_equal(cc$residue_pos, 4L)

  # a codon in exon 3: residue 12 of txA (CDS nt 34), residue 8 of txC
  # (CDS nt 22); txB skips the 20-nt exon 2, so it reads the codon in
  # another frame and has no residue number for it
  res3 <- map_codon_to_transcripts("chrT", "304,305,306", "+", cds)
  expect_setequal(res3$tx_id, c("txA", "txB", "txC"))
  expect_equal(res3$residue_pos[res3$tx_id == "txA"], 12L)
  expect_equal(res3$residue_pos[res3$tx_id == "txC"], 8L)
  expect_equal(res3$frame[res3$tx_id == "txB"], 1L)
  expect_true(is.na(res3$residue_pos[res3$tx_id == "txB"]))
})

test_that("map_codon_to_transcripts handles split codons and strand", {
  cds <- make_cds()
  res <- map_codon_to_transcripts("chrT", c(991, 500, 499), "-", cds)
  expect_equal(res$tx_id, "txD")
  expect_true(res$codon_split)
  expect_equal(res$exon_rank, "1,2")
  expect_equal(res$residue_pos, 4L)
  expect_equal(nrow(map_codon_to_transcripts("chrT", c(991, 500, 499), "+", cds)), 0)
})

test_that("transcript_codon_positions uses the first-segment phase", {
  cds2 <- make_cds()
  first <- cds2[["txA"]]
  first$cds_phase[1] <- 1L
  cds2[["txA"]] <- first
  cp <- transcript_codon_positions("txA", 1, cds2)
  expect_equal(unname(cp[1, ]), c(102L, 103L, 104L))
  expect_equal(attr(cp, "strand"), "+")
})

test_that("cds_by_transcript builds transcript-ordered CDS from GTF records", {
  gtf <- GenomicRanges::GRanges(
    "chrT",
    IRanges::IRanges(c(481, 991, 101, 201, 301, 50), c(500, 1000, 110, 220, 330, 60)),
    strand = c("-", "-", "+", "+", "+", "+"),
    type = c("CDS", "CDS", "CDS", "CDS", "CDS", "exon"),
    transcript_id = c("txD.2", "txD.2", "txA.1", "txA.1", "txA.1", "txA.1"),
    gene_id = c("G2.1", "G2.1", "G1.3", "G1.3", "G1.3", "G1.3"),
    phase = c(2L, 0L, 0L, 2L, 1L, NA)
  )
  cds <- cds_by_transcript(gtf)
  expect_setequal(names(cds), c("txA", "txD"))
  expect_equal(S4Vectors::mcols(cds)$gene_id[names(cds) == "txD"], "G2")
  d <- cds[["txD"]]
  expect_equal(GenomicRanges::start(d), c(991L, 481L))   # 5' exon first
  expect_equal(d$exon_rank, 1:2)
  expect_equal(d$cds_phase[1], 0L)
  expect_equal(length(cds[["txA"]]), 3L)                  # exon row dropped
  cp <- transcript_codon_positions("txD", 4, cds)
  expect_equal(unname(cp[1, ]), c(991L, 500L, 499L))
})
