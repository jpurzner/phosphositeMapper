#' Sequence-window rescue against annotated translations
#'
#' Places phosphosites that the EBI Proteins API cannot map (no
#' coordinates for the accession, non-canonical isoforms, deleted
#' entries) by searching the sequence around the site in the
#' translations of an annotation (GENCODE, Ensembl) and converting the
#' hit to a codon through that transcript's CDS. No liftover is
#' involved: the codon is on the build of the annotation supplied.
#'
#' @name rescue
NULL


#' Read a GENCODE or Ensembl protein FASTA
#'
#' @param fasta Path to a (gzipped) protein FASTA, for example GENCODE
#'   \code{gencode.vM38.pc_translations.fa.gz} or Ensembl
#'   \code{*.pep.all.fa.gz}.
#' @param strip_version Logical. Remove \code{.N} version suffixes from
#'   IDs. Default \code{TRUE}.
#'
#' @return A named character vector of protein sequences, named by
#'   transcript ID, with attributes \code{gene_id} and \code{gene_name}
#'   (parallel vectors; \code{NA} where the header does not carry them).
#'
#' @export
read_translations_fasta <- function(fasta, strip_version = TRUE) {
  aa <- Biostrings::readAAStringSet(fasta)
  hdr <- names(aa)
  seqs <- as.character(aa)
  if (all(grepl("^ENS[A-Z]*P[0-9.]+\\|ENS[A-Z]*T", hdr))) {
    # GENCODE: protein|transcript|gene|havana_gene|havana_tx|tx_name|gene_name|length
    f <- strsplit(hdr, "|", fixed = TRUE)
    tx <- vapply(f, `[`, "", 2)
    gid <- vapply(f, `[`, "", 3)
    gname <- vapply(f, function(v) if (length(v) >= 7) v[7] else NA_character_, "")
  } else {
    # Ensembl: >ENSMUSP... pep chromosome:... gene:ENSMUSG... transcript:ENSMUST... gene_symbol:Xyz
    grab <- function(key) {
      v <- regmatches(hdr, regexpr(paste0(key, ":[^ ]+"), hdr))
      out <- rep(NA_character_, length(hdr))
      out[grepl(paste0(key, ":"), hdr)] <- sub(paste0(key, ":"), "", v)
      out
    }
    tx <- grab("transcript")
    gid <- grab("gene")
    gname <- grab("gene_symbol")
  }
  if (strip_version) {
    tx <- sub("\\.[0-9]+(_PAR_Y)?$", "\\1", tx)
    gid <- sub("\\.[0-9]+(_PAR_Y)?$", "\\1", gid)
  }
  seqs <- sub("\\*$", "", seqs)
  names(seqs) <- tx
  attr(seqs, "gene_id") <- gid
  attr(seqs, "gene_name") <- gname
  seqs
}


#' Translate annotated CDSs from a genome
#'
#' Builds the translation of every transcript in \code{cds_by_tx} from
#' the genome sequence, for use with
#' \code{\link{rescue_by_gencode_window}} when no protein FASTA is at
#' hand. Leading nucleotides of an incomplete first codon
#' (\code{cds_phase}) are skipped, so residue 1 is the first complete
#' codon, matching \code{\link{transcript_codon_positions}}.
#'
#' @param cds_by_tx A \code{GRangesList} from
#'   \code{\link{cds_by_transcript}}.
#' @param genome A \code{BSgenome} on the same build as \code{cds_by_tx}.
#'
#' @return A named character vector of protein sequences (stop codon
#'   removed), named by transcript ID, with attribute \code{gene_id}.
#'
#' @export
translate_cds <- function(cds_by_tx, genome) {
  chr <- vapply(GenomicRanges::seqnames(cds_by_tx),
                function(s) as.character(s)[1], character(1))
  on_genome <- chr %in% GenomeInfoDb::seqlevels(genome)
  if (any(!on_genome)) {
    message(sum(!on_genome), " transcript(s) on sequences absent from the genome ",
            "(e.g. ", chr[!on_genome][1], ") are left untranslated")
  }
  out <- rep("", length(cds_by_tx))
  sel <- cds_by_tx[on_genome]
  GenomeInfoDb::seqlevels(sel, pruning.mode = "coarse") <-
    intersect(GenomeInfoDb::seqlevels(sel), GenomeInfoDb::seqlevels(genome))
  dna <- GenomicFeatures::extractTranscriptSeqs(genome, sel)
  ph <- vapply(sel, .first_phase, integer(1))
  w <- Biostrings::width(dna)
  start <- ph + 1L
  len <- ((w - ph) %/% 3L) * 3L
  ok <- len >= 3
  tl <- rep("", length(dna))
  if (any(ok)) {
    sub_dna <- Biostrings::subseq(dna[ok], start = start[ok], width = len[ok])
    aa <- suppressWarnings(Biostrings::translate(sub_dna, if.fuzzy.codon = "X"))
    tl[ok] <- sub("\\*$", "", as.character(aa))
  }
  out[on_genome] <- tl
  names(out) <- names(cds_by_tx)
  attr(out, "gene_id") <- S4Vectors::mcols(cds_by_tx)$gene_id
  out
}


#' Rescue unmapped phosphosites by searching sequence windows
#'
#' For each site, the window of residues \code{aa_position +/- half_window}
#' is taken from the supplied protein sequence and searched as a fixed
#' string in every annotated translation. Each hit is converted to a
#' genomic codon through that transcript's CDS (phase-aware, split codons
#' handled; see \code{\link{transcript_codon_positions}}).
#'
#' A site is \code{"rescued"} when every hit gives the same three
#' genomic nucleotides (the usual case: several isoforms of one gene).
#' If hits disagree, hits in the gene whose symbol matches
#' \code{sites$gene} are used when they agree with each other; otherwise
#' the site is \code{"ambiguous_window"} (typically paralogs with an
#' identical stretch) and is not placed.
#'
#' @param sites Data frame with columns \code{uniprot_id} and
#'   \code{aa_position}; optional \code{residue} (expected S/T/Y, checked
#'   against the protein sequence) and \code{gene} (symbol, used to break
#'   ties between loci).
#' @param protein_seqs Named character vector (or \code{AAStringSet}) of
#'   protein sequences, named by \code{uniprot_id}. See
#'   \code{\link{fetch_uniprot_sequences}}.
#' @param translations Named character vector of annotated translations,
#'   named by transcript ID, from \code{\link{read_translations_fasta}}
#'   or \code{\link{translate_cds}}. Optional attribute \code{gene_name}
#'   is used for tie-breaking.
#' @param cds_by_tx A \code{GRangesList} from
#'   \code{\link{cds_by_transcript}}, on the build you want the result
#'   in, with names matching \code{names(translations)}.
#' @param half_window Integer. Residues on each side of the site.
#'   Default \code{7} (a 15-mer).
#' @param min_window Integer. Minimum window length after clipping at the
#'   protein ends. Default \code{10}.
#'
#' @return A data frame with one row per row of \code{sites}:
#'   \code{outcome} (\code{"rescued"}, \code{"no_sequence"},
#'   \code{"out_of_range"}, \code{"residue_mismatch"},
#'   \code{"window_too_short"}, \code{"no_match"},
#'   \code{"cds_not_found"} or \code{"ambiguous_window"}),
#'   \code{chromosome}, \code{strand}, \code{codon_nt_pos}
#'   (comma-separated, transcript order), \code{genome_start},
#'   \code{genome_end}, \code{codon_split}, \code{tx_id} (first
#'   supporting transcript), \code{gene_id}, \code{gene_name},
#'   \code{n_tx} (supporting transcripts) and \code{n_loci} (distinct
#'   codon loci among all hits; > 1 flags a paralog window even when
#'   the gene symbol resolved it).
#'
#' @examples
#' \dontrun{
#' txdb <- AnnotationDbi::loadDb("gencode_vM38_txdb.sqlite")
#' cds <- cds_by_transcript(txdb)
#' tl <- read_translations_fasta("gencode.vM38.pc_translations.fa.gz")
#' seqs <- fetch_uniprot_sequences(unique(sites$uniprot_id))
#' res <- rescue_by_gencode_window(sites, seqs, tl, cds)
#' table(res$outcome)
#' }
#'
#' @export
rescue_by_gencode_window <- function(sites,
                                     protein_seqs,
                                     translations,
                                     cds_by_tx,
                                     half_window = 7L,
                                     min_window = 10L) {
  stopifnot(all(c("uniprot_id", "aa_position") %in% names(sites)))
  if (methods::is(protein_seqs, "XStringSet")) {
    protein_seqs <- stats::setNames(as.character(protein_seqs), names(protein_seqs))
  }
  tl_gene_name <- attr(translations, "gene_name")
  tl_gene_id <- attr(translations, "gene_id")
  keep_tl <- names(translations) %in% names(cds_by_tx) & nchar(translations) > 0
  tl_names <- names(translations)[keep_tl]
  tl_seqs <- unname(translations[keep_tl])
  tl_gname <- if (is.null(tl_gene_name)) rep(NA_character_, length(tl_names)) else tl_gene_name[keep_tl]
  tl_gid <- if (is.null(tl_gene_id)) rep(NA_character_, length(tl_names)) else tl_gene_id[keep_tl]
  cds_gid <- S4Vectors::mcols(cds_by_tx)$gene_id
  if (!is.null(cds_gid)) {
    from_cds <- cds_gid[match(tl_names, names(cds_by_tx))]
    tl_gid[is.na(tl_gid)] <- from_cds[is.na(tl_gid)]
  }

  n <- nrow(sites)
  pos <- as.integer(sites$aa_position)
  useq <- unname(protein_seqs[as.character(sites$uniprot_id)])
  out <- data.frame(
    outcome = rep(NA_character_, n), chromosome = NA_character_,
    strand = NA_character_, codon_nt_pos = NA_character_,
    genome_start = NA_integer_, genome_end = NA_integer_,
    codon_split = NA, tx_id = NA_character_, gene_id = NA_character_,
    gene_name = NA_character_, n_tx = NA_integer_, n_loci = NA_integer_,
    stringsAsFactors = FALSE
  )
  out$outcome[is.na(useq) | useq == ""] <- "no_sequence"
  todo <- is.na(out$outcome)
  out$outcome[todo & (is.na(pos) | pos < 1 | pos > nchar(useq))] <- "out_of_range"
  if ("residue" %in% names(sites)) {
    todo <- is.na(out$outcome)
    res_ok <- substr(useq, pos, pos) == as.character(sites$residue)
    out$outcome[todo & !is.na(sites$residue) & !res_ok] <- "residue_mismatch"
  }
  todo <- which(is.na(out$outcome))
  w0 <- pmax(1L, pos - half_window)
  w1 <- pmin(nchar(useq), pos + half_window)
  win <- substr(useq, w0, w1)
  site_off <- pos - w0
  short <- todo[nchar(win[todo]) < min_window]
  out$outcome[short] <- "window_too_short"
  todo <- setdiff(todo, short)
  if (length(todo) == 0) return(out)

  # Search every distinct window in one concatenated string
  big <- paste(tl_seqs, collapse = "#")
  starts <- cumsum(c(1L, nchar(tl_seqs) + 1L))[seq_along(tl_seqs)]
  wins <- unique(win[todo])
  hits <- lapply(wins, function(w) {
    m <- gregexpr(w, big, fixed = TRUE)[[1]]
    if (m[1] == -1) return(NULL)
    ti <- findInterval(m, starts)
    data.frame(t_idx = ti, t_pos0 = as.integer(m - starts[ti] + 1L))
  })
  names(hits) <- wins

  for (r in todo) {
    h <- hits[[win[r]]]
    if (is.null(h) || nrow(h) == 0) { out$outcome[r] <- "no_match"; next }
    p <- h$t_pos0 + site_off[r]
    txs <- tl_names[h$t_idx]
    cods <- lapply(seq_len(nrow(h)), function(j) {
      cp <- transcript_codon_positions(txs[j], p[j], cds_by_tx)
      if (anyNA(cp)) return(NULL)
      list(chr = attr(cp, "chromosome"), strand = attr(cp, "strand"),
           nt = as.integer(cp[1, ]))
    })
    okj <- which(!vapply(cods, is.null, logical(1)))
    if (length(okj) == 0) { out$outcome[r] <- "cds_not_found"; next }
    key <- vapply(cods[okj], function(x) paste(x$chr, paste(x$nt, collapse = ",")), "")
    out$n_loci[r] <- length(unique(key))
    pick <- okj
    if (length(unique(key)) > 1 && "gene" %in% names(sites) && !is.na(sites$gene[r]) &&
        nzchar(sites$gene[r])) {
      same <- !is.na(tl_gname[h$t_idx[okj]]) &
        toupper(tl_gname[h$t_idx[okj]]) == toupper(sites$gene[r])
      if (any(same) && length(unique(key[same])) == 1) {
        pick <- okj[same]
        key <- key[same]
      }
    }
    if (length(unique(key)) > 1) { out$outcome[r] <- "ambiguous_window"; next }
    best <- cods[[pick[1]]]
    t1 <- h$t_idx[pick[1]]
    out$outcome[r] <- "rescued"
    out$chromosome[r] <- best$chr
    out$strand[r] <- best$strand
    out$codon_nt_pos[r] <- paste(best$nt, collapse = ",")
    out$genome_start[r] <- min(best$nt)
    out$genome_end[r] <- max(best$nt)
    out$codon_split[r] <- abs(best$nt[3] - best$nt[1]) != 2L
    out$tx_id[r] <- tl_names[t1]
    out$gene_id[r] <- tl_gid[t1]
    out$gene_name[r] <- tl_gname[t1]
    out$n_tx[r] <- length(pick)
  }
  out
}
