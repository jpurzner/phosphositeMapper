#' Exact codon coordinates from CDS segments
#'
#' Phase-aware conversion between protein residue positions, CDS
#' nucleotide offsets and genomic positions. Every mapping in the
#' package goes through these functions, so codons that are split by an
#' intron, and exons that start part-way through a codon, are handled
#' the same way whatever the annotation source (EBI Proteins API,
#' GENCODE/Ensembl GTF, TxDb).
#'
#' @name codon
NULL


# Internal: order CDS segments in transcript order and return a layout
# with cumulative CDS nucleotide offsets.
#
# lo, hi: genomic start/end of each CDS segment (any order; lo <= hi is
#   enforced). strand: "+" or "-" (single value).
.cds_layout <- function(lo, hi, strand, exon_id = NULL) {
  lo0 <- pmin(lo, hi)
  hi0 <- pmax(lo, hi)
  o <- if (identical(strand, "-")) order(-hi0) else order(lo0)
  lo0 <- lo0[o]
  hi0 <- hi0[o]
  len <- hi0 - lo0 + 1
  cum_end <- cumsum(len)
  data.frame(
    lo = lo0,
    hi = hi0,
    len = len,
    cum_start = cum_end - len + 1,
    cum_end = cum_end,
    exon_rank = seq_along(lo0),
    exon_id = if (is.null(exon_id)) NA_character_ else as.character(exon_id[o]),
    stringsAsFactors = FALSE
  )
}


# Internal: genomic position of CDS nucleotide k (1-based, transcript
# order) given a layout from .cds_layout(). Vectorised over k; returns
# NA for k outside the CDS.
.cds_nt_to_genome <- function(k, layout, strand) {
  e <- findInterval(k, layout$cum_start)
  ok <- !is.na(k) & e >= 1 & k <= layout$cum_end[pmax(e, 1)] &
    k <= layout$cum_end[nrow(layout)]
  out <- rep(NA_real_, length(k))
  if (!any(ok)) return(out)
  off <- k[ok] - layout$cum_start[e[ok]]
  out[ok] <- if (identical(strand, "-")) {
    layout$hi[e[ok]] - off
  } else {
    layout$lo[e[ok]] + off
  }
  out
}


#' Genomic positions of the codon for a protein residue
#'
#' Walks the CDS nucleotides of one transcript in transcript order, so
#' the result is exact when an exon starts part-way through a codon and
#' when a codon is split across an exon junction. This replaces the
#' per-exon interpolation (\code{exon_start + 3 * offset}) used before
#' version 0.2.0, which ignored codon phase and placed about half of
#' the codons downstream of a phase-shifted junction 1-2 nt off.
#'
#' @param protein_pos Integer vector of residue positions (1-based).
#' @param cds_start,cds_end Integer vectors with the genomic start and
#'   end of each CDS segment of one transcript (any order; start and
#'   end may be swapped, as in EBI minus-strand records).
#' @param strand \code{"+"} or \code{"-"}.
#' @param first_phase Integer 0, 1 or 2. Number of nucleotides at the 5'
#'   end of the CDS that belong to an incomplete codon (the GTF
#'   \code{phase} of the first CDS segment; non-zero only for transcripts
#'   with an incomplete 5' CDS). Residue 1 is the first complete codon.
#'
#' @return Integer matrix with one row per \code{protein_pos} and
#'   columns \code{nt1}, \code{nt2}, \code{nt3}: the genomic positions
#'   of the three codon nucleotides in transcript (5' to 3') order.
#'   Rows are \code{NA} when the residue lies outside the CDS.
#'
#' @examples
#' # Two exons on the minus strand; residue 3 is split by the intron
#' codon_genomic_positions(1:4, cds_start = c(1000, 500),
#'                         cds_end = c(993, 490), strand = "-")
#'
#' @export
codon_genomic_positions <- function(protein_pos,
                                    cds_start,
                                    cds_end,
                                    strand,
                                    first_phase = 0L) {
  stopifnot(length(cds_start) == length(cds_end), length(strand) == 1)
  keep <- !is.na(cds_start) & !is.na(cds_end)
  layout <- .cds_layout(cds_start[keep], cds_end[keep], strand)
  first_phase <- as.integer(first_phase %||% 0L)
  if (is.na(first_phase)) first_phase <- 0L
  pos <- as.integer(protein_pos)
  out <- matrix(NA_integer_, nrow = length(pos), ncol = 3,
                dimnames = list(NULL, c("nt1", "nt2", "nt3")))
  if (nrow(layout) == 0) return(out)
  for (j in 1:3) {
    k <- first_phase + (pos - 1L) * 3L + j
    k[!is.na(pos) & pos < 1] <- NA
    out[, j] <- as.integer(.cds_nt_to_genome(k, layout, strand))
  }
  out[rowSums(is.na(out)) > 0, ] <- NA_integer_
  out
}


#' Genomic segments covered by a run of residues
#'
#' Returns one genomic segment per CDS exon touched by residues
#' \code{protein_start} to \code{protein_end}, using exact CDS
#' nucleotide offsets (see \code{\link{codon_genomic_positions}}).
#'
#' @inheritParams codon_genomic_positions
#' @param protein_start,protein_end Integer. First and last residue.
#' @param exon_id Optional character vector of exon identifiers, parallel
#'   to \code{cds_start}.
#'
#' @return A data frame with columns \code{start}, \code{end},
#'   \code{exon_id}, \code{exon_rank} (rank of the exon among the CDS
#'   exons of the transcript, 5' to 3'), \code{cds_nt_start} and
#'   \code{cds_nt_end} (offsets within the CDS). Segments are in
#'   transcript order. Zero rows if the range is outside the CDS.
#'
#' @export
residue_range_segments <- function(protein_start,
                                   protein_end,
                                   cds_start,
                                   cds_end,
                                   strand,
                                   first_phase = 0L,
                                   exon_id = NULL) {
  keep <- !is.na(cds_start) & !is.na(cds_end)
  layout <- .cds_layout(cds_start[keep], cds_end[keep], strand,
                        if (is.null(exon_id)) NULL else exon_id[keep])
  empty <- data.frame(start = numeric(0), end = numeric(0),
                      exon_id = character(0), exon_rank = integer(0),
                      cds_nt_start = numeric(0), cds_nt_end = numeric(0),
                      stringsAsFactors = FALSE)
  if (nrow(layout) == 0) return(empty)
  first_phase <- as.integer(first_phase %||% 0L)
  if (is.na(first_phase)) first_phase <- 0L
  k0 <- first_phase + (as.integer(protein_start) - 1L) * 3L + 1L
  k1 <- first_phase + as.integer(protein_end) * 3L
  if (k0 < 1 || k1 > max(layout$cum_end) || k1 < k0) return(empty)
  hit <- which(layout$cum_start <= k1 & layout$cum_end >= k0)
  segs <- lapply(hit, function(e) {
    a <- max(k0, layout$cum_start[e])
    b <- min(k1, layout$cum_end[e])
    ga <- .cds_nt_to_genome(a, layout, strand)
    gb <- .cds_nt_to_genome(b, layout, strand)
    data.frame(start = as.integer(min(ga, gb)), end = as.integer(max(ga, gb)),
               exon_id = layout$exon_id[e], exon_rank = layout$exon_rank[e],
               cds_nt_start = as.integer(a), cds_nt_end = as.integer(b),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, segs)
}


#' Build a per-transcript CDS list with the phase of each segment
#'
#' Convenience constructor for the \code{cds_by_tx} argument of
#' \code{\link{map_codon_to_transcripts}} and
#' \code{\link{rescue_by_gencode_window}}.
#'
#' @param x A \code{TxDb} (for example from
#'   \code{txdbmaker::makeTxDbFromGFF()} or \code{AnnotationDbi::loadDb()})
#'   or a \code{GRanges} imported from a GTF with
#'   \code{rtracklayer::import()} (rows with \code{type == "CDS"} and a
#'   \code{transcript_id} column are used).
#' @param strip_version Logical. Remove the \code{.N} version suffix from
#'   transcript IDs. Default \code{TRUE}.
#'
#' @return A \code{GRangesList} named by transcript ID. Each element holds
#'   the CDS segments of one transcript in transcript order with metadata
#'   columns \code{exon_rank} and \code{cds_phase} (\code{NA} if the
#'   source has no phase information). A \code{gene_id} metadata column
#'   on the list (\code{mcols(result)$gene_id}) is filled when available.
#'
#' @export
cds_by_transcript <- function(x, strip_version = TRUE) {
  if (methods::is(x, "TxDb")) {
    if (!requireNamespace("GenomicFeatures", quietly = TRUE)) {
      stop("GenomicFeatures is required for a TxDb input")
    }
    grl <- GenomicFeatures::cdsBy(x, by = "tx", use.names = TRUE)
    flat <- unlist(grl, use.names = TRUE)
    ph <- tryCatch({
      sel <- suppressMessages(AnnotationDbi::select(
        x, keys = unique(names(flat)), keytype = "TXNAME",
        columns = c("TXNAME", "CDSID", "CDSPHASE")))
      sel <- sel[!is.na(sel$CDSID), , drop = FALSE]
      key <- paste(sel$TXNAME, sel$CDSID)
      sel$CDSPHASE[match(paste(names(flat), flat$cds_id), key)]
    }, error = function(e) rep(NA_integer_, length(flat)))
    flat$cds_phase <- as.integer(ph)
    S4Vectors::mcols(flat) <- S4Vectors::mcols(flat)[, c("exon_rank", "cds_phase")]
    tx <- names(flat)
    names(flat) <- NULL
    grl <- S4Vectors::splitAsList(flat, factor(tx, levels = unique(tx)))
    gid <- tryCatch({
      tx <- GenomicFeatures::transcripts(x, columns = c("tx_name", "gene_id"))
      g <- vapply(tx$gene_id, function(v) if (length(v)) v[1] else NA_character_,
                  character(1))
      g[match(names(grl), tx$tx_name)]
    }, error = function(e) rep(NA_character_, length(grl)))
  } else if (methods::is(x, "GRanges")) {
    m <- S4Vectors::mcols(x)
    if (!all(c("type", "transcript_id") %in% names(m))) {
      stop("GRanges input needs 'type' and 'transcript_id' columns (rtracklayer::import of a GTF)")
    }
    x <- x[!is.na(m$type) & m$type == "CDS"]
    m <- S4Vectors::mcols(x)
    tx <- as.character(m$transcript_id)
    phase <- if ("phase" %in% names(m)) as.integer(m$phase) else NA_integer_
    gene <- if ("gene_id" %in% names(m)) as.character(m$gene_id) else NA_character_
    flat <- GenomicRanges::GRanges(GenomicRanges::seqnames(x),
                                   IRanges::ranges(x),
                                   strand = GenomicRanges::strand(x),
                                   cds_phase = phase)
    s <- as.character(GenomicRanges::strand(flat))
    o <- order(tx, ifelse(s == "-", -GenomicRanges::start(flat),
                          GenomicRanges::start(flat)))
    flat <- flat[o]
    tx <- tx[o]
    gene <- if (length(gene) > 1) gene[o] else rep(NA_character_, length(tx))
    flat$exon_rank <- stats::ave(seq_along(tx), tx, FUN = seq_along)
    S4Vectors::mcols(flat) <- S4Vectors::mcols(flat)[, c("exon_rank", "cds_phase")]
    grl <- S4Vectors::splitAsList(flat, factor(tx, levels = unique(tx)))
    gid <- gene[match(names(grl), tx)]
  } else {
    stop("x must be a TxDb or a GRanges imported from a GTF")
  }
  if (strip_version) {
    names(grl) <- sub("\\.[0-9]+(_PAR_Y)?$", "\\1", names(grl))
    gid <- sub("\\.[0-9]+(_PAR_Y)?$", "\\1", gid)
  }
  S4Vectors::mcols(grl)$gene_id <- gid
  grl
}


# Internal: phase of the first CDS segment of a transcript (0 if unknown)
.first_phase <- function(gr) {
  m <- S4Vectors::mcols(gr)
  if (!"cds_phase" %in% names(m) || length(gr) == 0) return(0L)
  p <- as.integer(m$cds_phase[1])
  if (is.na(p)) 0L else p
}


#' Genomic codon positions for a residue of an annotated transcript
#'
#' @param tx_id Character. Transcript ID (a name of \code{cds_by_tx}).
#' @param protein_pos Integer vector of residue positions in that
#'   transcript's translation.
#' @param cds_by_tx A \code{GRangesList} from
#'   \code{\link{cds_by_transcript}}.
#'
#' @return As \code{\link{codon_genomic_positions}}, with attributes
#'   \code{chromosome} and \code{strand}.
#'
#' @export
transcript_codon_positions <- function(tx_id, protein_pos, cds_by_tx) {
  gr <- cds_by_tx[[tx_id]]
  s <- as.character(GenomicRanges::strand(gr))[1]
  out <- codon_genomic_positions(protein_pos,
                                 GenomicRanges::start(gr),
                                 GenomicRanges::end(gr),
                                 strand = s,
                                 first_phase = .first_phase(gr))
  attr(out, "chromosome") <- as.character(GenomicRanges::seqnames(gr))[1]
  attr(out, "strand") <- s
  out
}


#' Transcript-level coordinates of a genomic codon
#'
#' Given the three genomic nucleotides of a codon, finds every
#' transcript whose CDS contains all three and reports where the codon
#' sits in each: the CDS nucleotide offset, the residue number in that
#' isoform's translation, the CDS exon rank(s), whether the codon is
#' split by an intron in that isoform, and whether it is read in the
#' same frame. Use it to ask which isoforms encode a phosphosite and at
#' which residue number.
#'
#' @param chromosome Character. Chromosome of the codon (must match the
#'   seqlevels style of \code{cds_by_tx}).
#' @param codon_nt_pos Integer vector of length 3: genomic positions of
#'   the codon nucleotides in transcript order (as returned by
#'   \code{\link{codon_genomic_positions}}), or a comma-separated string.
#' @param strand \code{"+"} or \code{"-"}.
#' @param cds_by_tx A \code{GRangesList} from
#'   \code{\link{cds_by_transcript}}.
#' @param genome Optional \code{BSgenome} (or anything
#'   \code{Biostrings::getSeq()} accepts). If given, the codon is
#'   extracted and translated, and returned as \code{residue}.
#'
#' @return A data frame with one row per transcript whose CDS covers all
#'   three nucleotides: \code{tx_id}, \code{gene_id}, \code{cds_nt_start}
#'   (offset of the codon's first nucleotide within the CDS, 1-based),
#'   \code{frame} (0 when the codon is read in frame in that isoform),
#'   \code{residue_pos} (residue number in that isoform's translation;
#'   \code{NA} when out of frame), \code{exon_rank} (CDS exon rank(s) of
#'   the codon, comma-separated if split), \code{codon_split},
#'   \code{n_cds_exons}, \code{cds_codons} (complete codons in the CDS;
#'   includes the stop codon when the annotation does, as TxDbs built by
#'   txdbmaker do) and, if \code{genome} is given, \code{residue}. Zero rows if no transcript covers the codon.
#'
#' @examples
#' \dontrun{
#' txdb <- AnnotationDbi::loadDb("gencode_vM38_txdb.sqlite")
#' cds <- cds_by_transcript(txdb)
#' map_codon_to_transcripts("chr4", c(129117423, 129117422, 129117421),
#'                          "-", cds)
#' }
#'
#' @export
map_codon_to_transcripts <- function(chromosome,
                                     codon_nt_pos,
                                     strand,
                                     cds_by_tx,
                                     genome = NULL) {
  if (is.character(codon_nt_pos)) {
    codon_nt_pos <- as.integer(strsplit(codon_nt_pos, ",", fixed = TRUE)[[1]])
  }
  stopifnot(length(codon_nt_pos) == 3, !anyNA(codon_nt_pos))
  empty <- data.frame(tx_id = character(0), gene_id = character(0),
                      cds_nt_start = integer(0), frame = integer(0),
                      residue_pos = integer(0), exon_rank = character(0),
                      codon_split = logical(0), n_cds_exons = integer(0),
                      cds_codons = integer(0), stringsAsFactors = FALSE)

  nts <- GenomicRanges::GRanges(chromosome, IRanges::IRanges(codon_nt_pos, width = 1),
                                strand = strand)
  flat <- unlist(cds_by_tx, use.names = FALSE)
  tx_of <- rep(seq_along(cds_by_tx), S4Vectors::elementNROWS(cds_by_tx))
  hits <- GenomicRanges::findOverlaps(nts, flat, ignore.strand = FALSE)
  if (length(hits) == 0) return(empty)
  hit_tx <- tx_of[S4Vectors::subjectHits(hits)]
  covered <- tapply(S4Vectors::queryHits(hits), hit_tx,
                    function(q) length(unique(q)))
  cand <- as.integer(names(covered)[covered == 3])
  if (length(cand) == 0) return(empty)

  gene_ids <- S4Vectors::mcols(cds_by_tx)$gene_id
  rows <- lapply(cand, function(t) {
    gr <- cds_by_tx[[t]]
    lay <- .cds_layout(GenomicRanges::start(gr), GenomicRanges::end(gr), strand)
    # CDS offset of each codon nt
    e <- vapply(codon_nt_pos, function(p) which(lay$lo <= p & lay$hi >= p)[1],
                integer(1))
    off <- if (identical(strand, "-")) lay$hi[e] - codon_nt_pos else codon_nt_pos - lay$lo[e]
    k <- lay$cum_start[e] + off
    if (!all(diff(k) == 1)) return(NULL)  # nts not consecutive in this CDS
    ph <- .first_phase(gr)
    fr <- (k[1] - 1L - ph) %% 3L
    total <- max(lay$cum_end)
    data.frame(
      tx_id = names(cds_by_tx)[t],
      gene_id = if (is.null(gene_ids)) NA_character_ else gene_ids[t],
      cds_nt_start = as.integer(k[1]),
      frame = as.integer(fr),
      residue_pos = if (fr == 0) as.integer((k[1] - 1L - ph) %/% 3L + 1L) else NA_integer_,
      exon_rank = paste(unique(lay$exon_rank[e]), collapse = ","),
      codon_split = length(unique(e)) > 1,
      n_cds_exons = nrow(lay),
      cds_codons = as.integer((total - ph) %/% 3L),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(empty)
  if (!is.null(genome)) {
    seg <- GenomicRanges::GRanges(chromosome, IRanges::IRanges(codon_nt_pos, width = 1),
                                  strand = strand)
    dna <- paste(as.character(Biostrings::getSeq(genome, seg)), collapse = "")
    out$residue <- as.character(Biostrings::translate(Biostrings::DNAString(dna),
                                                      if.fuzzy.codon = "X"))
  }
  out[order(out$frame, out$tx_id), , drop = FALSE]
}
