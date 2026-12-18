#' UniProt API utilities for phosphosite rescue mapping
#'
#' Functions for resolving UniProt accessions, fetching protein sequences,
#' searching for peptides within sequences, and obtaining genomic
#' coordinates from the EBI Proteins API.
#'
#' @name uniprot
NULL


#' Resolve a UniProt accession to its current primary accession
#'
#' Queries the UniProt REST API to detect whether an accession has been
#' merged, replaced, or made inactive. Does not follow HTTP redirects,
#' so that 303 responses (merged entries) can be detected and the new
#' accession extracted.
#'
#' @param uniprot_id Character. UniProt accession to resolve.
#' @param timeout Numeric. HTTP timeout in seconds. Default \code{30}.
#'
#' @return A list with components:
#' \describe{
#'   \item{old_id}{Original accession.}
#'   \item{new_id}{Current primary accession (same as \code{old_id}
#'     if not redirected).}
#'   \item{redirected}{Logical. \code{TRUE} if the accession was
#'     merged or replaced.}
#'   \item{active}{Logical. \code{TRUE} if the entry is active.}
#'   \item{error}{Character or \code{NA}. Error message on failure.}
#' }
#'
#' @examples
#' \dontrun{
#' resolve_uniprot_accession("P12345")
#' resolve_uniprot_accession("Q99999")  # may be obsolete
#' }
#'
#' @importFrom httr GET timeout config status_code headers content
#' @export
resolve_uniprot_accession <- function(uniprot_id, timeout = 30) {
  url <- paste0("https://rest.uniprot.org/uniprotkb/", uniprot_id, ".json")

  result <- list(
    old_id = uniprot_id,
    new_id = uniprot_id,
    redirected = FALSE,
    active = TRUE,
    error = NA_character_
  )

  tryCatch({
    resp <- httr::GET(url, httr::timeout(timeout),
                      httr::config(followlocation = FALSE))
    code <- httr::status_code(resp)

    if (code == 303) {
      redirect_url <- httr::headers(resp)$location
      if (!is.null(redirect_url)) {
        new_id <- sub(".*uniprotkb/([A-Za-z0-9]+).*", "\\1", redirect_url)
        if (nchar(new_id) > 0 && new_id != uniprot_id) {
          result$new_id <- new_id
          result$redirected <- TRUE
        }
      }
    } else if (code == 200) {
      data <- httr::content(resp, as = "parsed", simplifyVector = FALSE)
      primary <- data$primaryAccession
      entry_type <- data$entryType %||% ""

      if (!is.null(primary) && primary != uniprot_id) {
        result$new_id <- primary
        result$redirected <- TRUE
      }
      if (grepl("Inactive", entry_type, ignore.case = TRUE)) {
        result$active <- FALSE
      }
    } else if (code %in% c(400, 404)) {
      result$active <- FALSE
      result$error <- paste("HTTP", code)
    } else {
      # Fallback: try FASTA endpoint
      fasta_resp <- httr::GET(
        paste0("https://rest.uniprot.org/uniprotkb/", uniprot_id, ".fasta"),
        httr::timeout(timeout),
        httr::config(followlocation = FALSE)
      )
      if (httr::status_code(fasta_resp) == 303) {
        redirect_url <- httr::headers(fasta_resp)$location
        if (!is.null(redirect_url)) {
          new_id <- sub(".*uniprotkb/([A-Za-z0-9]+).*", "\\1", redirect_url)
          if (nchar(new_id) > 0 && new_id != uniprot_id) {
            result$new_id <- new_id
            result$redirected <- TRUE
          }
        }
      } else if (httr::status_code(fasta_resp) != 200) {
        result$active <- FALSE
        result$error <- paste("HTTP", code, "(json),",
                              httr::status_code(fasta_resp), "(fasta)")
      }
    }
  }, error = function(e) {
    result$error <<- e$message
  })

  result
}


#' Batch resolve UniProt accessions
#'
#' Resolves a vector of UniProt accessions, applying rate limiting
#' between requests.
#'
#' @param uniprot_ids Character vector of UniProt accessions.
#' @param delay Numeric. Delay between API requests in seconds.
#'   Default \code{0.1}.
#' @param verbose Logical. Print progress messages. Default \code{TRUE}.
#'
#' @return A data frame with columns: \code{old_id}, \code{new_id},
#'   \code{redirected}, \code{active}, \code{error}.
#'
#' @export
resolve_uniprot_accessions <- function(uniprot_ids,
                                       delay = 0.1,
                                       verbose = TRUE) {
  unique_ids <- unique(uniprot_ids)
  if (verbose) message("Resolving ", length(unique_ids), " UniProt accessions...")

  results <- vector("list", length(unique_ids))
  for (i in seq_along(unique_ids)) {
    if (verbose && i %% 50 == 0) {
      message("  ", i, "/", length(unique_ids), "...")
    }
    results[[i]] <- resolve_uniprot_accession(unique_ids[i])
    if (i < length(unique_ids)) Sys.sleep(delay)
  }

  df <- do.call(rbind, lapply(results, as.data.frame, stringsAsFactors = FALSE))

  if (verbose) {
    n_redirect <- sum(df$redirected)
    n_inactive <- sum(!df$active)
    message("  ", n_redirect, " redirected, ", n_inactive, " inactive/missing")
  }

  df
}


#' Fetch a protein sequence from UniProt
#'
#' Downloads the canonical protein sequence for a given UniProt
#' accession via the FASTA endpoint.
#'
#' @param uniprot_id Character. UniProt accession.
#' @param timeout Numeric. HTTP timeout in seconds. Default \code{30}.
#'
#' @return Character string of the protein sequence (no header, no
#'   whitespace), or \code{NA} on failure.
#'
#' @examples
#' \dontrun{
#' seq <- fetch_uniprot_fasta("P12345")
#' nchar(seq)
#' }
#'
#' @importFrom httr GET timeout config status_code content
#' @export
fetch_uniprot_fasta <- function(uniprot_id, timeout = 30) {
  url <- paste0("https://rest.uniprot.org/uniprotkb/", uniprot_id, ".fasta")

  tryCatch({
    resp <- httr::GET(url, httr::timeout(timeout),
                      httr::config(followlocation = TRUE))
    if (httr::status_code(resp) == 200) {
      lines <- strsplit(
        httr::content(resp, "text", encoding = "UTF-8"), "\n"
      )[[1]]
      seq <- paste(lines[!grepl("^>", lines)], collapse = "")
      return(gsub("\\s+", "", seq))
    }
    NA_character_
  }, error = function(e) {
    NA_character_
  })
}


#' Batch fetch UniProt sequences
#'
#' Downloads protein sequences for multiple UniProt accessions with
#' rate limiting.
#'
#' @param uniprot_ids Character vector of UniProt accessions.
#' @param delay Numeric. Delay between requests in seconds.
#'   Default \code{0.1}.
#' @param verbose Logical. Print progress. Default \code{TRUE}.
#'
#' @return Named character vector (names = UniProt IDs, values =
#'   sequences or \code{NA}).
#'
#' @export
fetch_uniprot_sequences <- function(uniprot_ids,
                                    delay = 0.1,
                                    verbose = TRUE) {
  unique_ids <- unique(uniprot_ids)
  if (verbose) message("Fetching ", length(unique_ids), " UniProt sequences...")

  seqs <- stats::setNames(character(length(unique_ids)), unique_ids)
  for (i in seq_along(unique_ids)) {
    if (verbose && i %% 50 == 0) {
      message("  ", i, "/", length(unique_ids), "...")
    }
    seqs[i] <- fetch_uniprot_fasta(unique_ids[i])
    if (i < length(unique_ids)) Sys.sleep(delay)
  }

  n_found <- sum(!is.na(seqs))
  if (verbose) message("  Retrieved ", n_found, "/", length(unique_ids), " sequences")

  seqs
}


#' Find a peptide in a protein sequence
#'
#' Locates a peptide within a full protein sequence and returns the
#' confirmed or corrected phosphosite position. Uses three strategies:
#' (1) check the expected position, (2) full-sequence string search,
#' (3) fuzzy search allowing 1 mismatch near the expected position.
#'
#' @param protein_sequence Character. Full protein sequence.
#' @param peptide Character. Peptide sequence (may contain \code{"x"}
#'   characters for N/C-terminal truncation).
#' @param phosphosite_pos Integer. Expected phosphosite position in the
#'   protein (1-based).
#'
#' @return A list with:
#' \describe{
#'   \item{found}{Logical.}
#'   \item{peptide_start}{Integer start position in the protein.}
#'   \item{peptide_end}{Integer end position in the protein.}
#'   \item{phosphosite_pos}{Confirmed or corrected phosphosite position.}
#'   \item{search_method}{Character describing which strategy matched:
#'     \code{"expected_position"}, \code{"sequence_search"},
#'     \code{"fuzzy_N_mismatch"}, or \code{NA}.}
#' }
#'
#' @examples
#' \dontrun{
#' find_peptide_in_sequence("MABCDEFGHIJKLMNOP", "FGHIJKL", 11)
#' }
#'
#' @export
find_peptide_in_sequence <- function(protein_sequence,
                                     peptide,
                                     phosphosite_pos) {
  result <- list(
    found = FALSE,
    peptide_start = NA_integer_,
    peptide_end = NA_integer_,
    phosphosite_pos = phosphosite_pos,
    search_method = NA_character_
  )

  if (is.na(protein_sequence) || is.na(peptide) || nchar(peptide) == 0) {
    return(result)
  }

  clean_pep <- gsub("x", "", peptide)
  if (nchar(clean_pep) == 0) return(result)

  pep_len <- nchar(clean_pep)

  # Method 1: Check expected location (peptide centered on phosphosite)
  half_len <- floor(pep_len / 2)
  expected_start <- phosphosite_pos - half_len
  expected_end <- expected_start + pep_len - 1

  if (expected_start >= 1 && expected_end <= nchar(protein_sequence)) {
    region <- substr(protein_sequence, expected_start, expected_end)
    if (identical(region, clean_pep)) {
      result$found <- TRUE
      result$peptide_start <- expected_start
      result$peptide_end <- expected_end
      result$search_method <- "expected_position"
      return(result)
    }
  }

  # Method 2: Direct string search in full sequence
  match_pos <- regexpr(clean_pep, protein_sequence, fixed = TRUE)
  if (match_pos[1] > 0) {
    pep_start <- as.integer(match_pos[1])
    pep_end <- pep_start + pep_len - 1

    x_start <- nchar(peptide) - nchar(sub("^x+", "", peptide))
    x_end <- nchar(peptide) - nchar(sub("x+$", "", peptide))

    if (x_end > 0) {
      phospho_offset <- floor(nchar(peptide) / 2) - x_start
    } else if (x_start > 0) {
      phospho_offset <- floor(nchar(peptide) / 2) - x_start
    } else {
      phospho_offset <- floor(pep_len / 2)
    }

    corrected_pos <- pep_start + phospho_offset

    result$found <- TRUE
    result$peptide_start <- pep_start
    result$peptide_end <- pep_end
    result$phosphosite_pos <- corrected_pos
    result$search_method <- "sequence_search"
    return(result)
  }

  # Method 3: Fuzzy search (1 mismatch) near expected position
  seq_len_total <- nchar(protein_sequence)
  search_from <- max(1, phosphosite_pos - pep_len)
  search_to <- min(seq_len_total - pep_len + 1, phosphosite_pos + pep_len)

  for (start in search_from:search_to) {
    region <- substr(protein_sequence, start, start + pep_len - 1)
    mismatches <- sum(
      strsplit(region, "")[[1]] != strsplit(clean_pep, "")[[1]]
    )
    if (mismatches <= 1) {
      result$found <- TRUE
      result$peptide_start <- start
      result$peptide_end <- start + pep_len - 1
      result$phosphosite_pos <- start + floor(pep_len / 2)
      result$search_method <- paste0("fuzzy_", mismatches, "_mismatch")
      return(result)
    }
  }

  result
}


#' Query EBI Proteins API for genomic coordinates
#'
#' Retrieves genomic coordinates (chromosome, strand, CDS exon
#' boundaries) for a protein from the EBI Proteins API
#' (\code{/proteins/api/coordinates/{accession}}).
#'
#' @details
#' Coordinates are on the assembly EBI currently uses (GRCm39 for mouse,
#' GRCh38 for human); check \code{assembly} before overlapping them with
#' annotation on another build. The API returns an empty result for many
#' current accessions and for every non-canonical isoform (\code{-n})
#' accession; use \code{\link{rescue_by_gencode_window}} for those.
#' When the protein maps to several Ensembl transcripts, the first
#' \code{gnCoordinate} record whose CDS encodes a protein of the same
#' length as the UniProt sequence is used (else the first record); all
#' records are kept in \code{all_records}. If no record matches,
#' \code{record_matches_sequence} is \code{FALSE}: the Ensembl transcript
#' encodes a different isoform, UniProt residue numbers do not apply to
#' it, and codons placed from it are often wrong. Place those sites with
#' \code{\link{rescue_by_gencode_window}} instead.
#'
#' @param uniprot_id Character. UniProt accession.
#' @param timeout Numeric. HTTP timeout in seconds. Default \code{30}.
#'
#' @return A list with:
#' \describe{
#'   \item{success}{Logical.}
#'   \item{sequence}{Protein sequence.}
#'   \item{chromosome}{Chromosome (with "chr" prefix).}
#'   \item{strand}{\code{"+"} or \code{"-"}.}
#'   \item{assembly}{Genome assembly name.}
#'   \item{ensembl_gene_id}{Ensembl gene ID.}
#'   \item{ensembl_transcript_id}{Ensembl transcript ID.}
#'   \item{ensembl_translation_id}{Ensembl translation ID.}
#'   \item{exons}{Data frame of CDS exon coordinates in transcript order
#'     with columns \code{protein_start}, \code{protein_end},
#'     \code{genome_start}, \code{genome_end}, \code{exon_id}.}
#'   \item{record_matches_sequence}{Logical. The chosen record's last
#'     exon ends at the last residue of \code{sequence}.}
#'   \item{all_records}{List of the same fields for every
#'     \code{gnCoordinate} record.}
#'   \item{error}{Error message or \code{NA}.}
#' }
#'
#' @seealso \code{\link{parse_ebi_coordinates}} to parse a saved response.
#'
#' @importFrom httr GET add_headers timeout status_code content
#' @export
query_ebi_coordinates <- function(uniprot_id, timeout = 30) {
  url <- paste0("https://www.ebi.ac.uk/proteins/api/coordinates/", uniprot_id)
  resp <- tryCatch(
    httr::GET(url, httr::add_headers(Accept = "application/json"),
              httr::timeout(timeout)),
    error = function(e) e
  )
  if (inherits(resp, "error")) {
    out <- .empty_ebi_result()
    out$error <- conditionMessage(resp)
    return(out)
  }
  if (httr::status_code(resp) != 200) {
    out <- .empty_ebi_result()
    out$error <- paste("HTTP", httr::status_code(resp))
    return(out)
  }
  parse_ebi_coordinates(httr::content(resp, as = "text", encoding = "UTF-8"))
}


.empty_ebi_result <- function() {
  list(
    success = FALSE,
    sequence = NA_character_,
    chromosome = NA_character_,
    strand = NA_character_,
    assembly = NA_character_,
    ensembl_gene_id = NA_character_,
    ensembl_transcript_id = NA_character_,
    ensembl_translation_id = NA_character_,
    exons = NULL,
    record_matches_sequence = NA,
    all_records = list(),
    error = NA_character_
  )
}


#' Parse an EBI Proteins API coordinates response
#'
#' Parses the JSON returned by the EBI Proteins coordinates endpoint (as
#' text, or a path to a saved \code{.json} file) into the list returned
#' by \code{\link{query_ebi_coordinates}}. Use it to work from cached
#' responses without network access.
#'
#' @param json Character. JSON text, or the path to a file containing it.
#'
#' @return See \code{\link{query_ebi_coordinates}}.
#'
#' @importFrom jsonlite fromJSON
#' @export
parse_ebi_coordinates <- function(json) {
  result <- .empty_ebi_result()
  if (length(json) == 1 && !grepl("^\\s*[\\[{]", json) && file.exists(json)) {
    json <- paste(readLines(json, warn = FALSE), collapse = "\n")
  }
  parsed <- tryCatch(jsonlite::fromJSON(json, simplifyVector = FALSE),
                     error = function(e) e)
  if (inherits(parsed, "error")) {
    result$error <- paste("JSON parse error:", conditionMessage(parsed))
    return(result)
  }
  if (is.list(parsed) && is.null(names(parsed))) {
    # array form: take the first entry
    if (length(parsed) == 0) {
      result$error <- "No genomic coordinates available"
      return(result)
    }
    parsed <- parsed[[1]]
  }
  result$sequence <- parsed$sequence %||% NA_character_

  pos_of <- function(loc, which_end) {
    v <- loc[[which_end]]
    if (is.list(v)) v <- v$position
    if (is.null(v)) NA_real_ else as.numeric(v)
  }

  records <- lapply(parsed$gnCoordinate %||% list(), function(gc) {
    gl <- gc$genomicLocation
    if (is.null(gl) || is.null(gl$chromosome)) return(NULL)
    ex <- gl$exon %||% list()
    exons <- if (length(ex)) {
      do.call(rbind, lapply(ex, function(e) data.frame(
        protein_start = pos_of(e$proteinLocation, "begin"),
        protein_end = pos_of(e$proteinLocation, "end"),
        genome_start = pos_of(e$genomeLocation, "begin"),
        genome_end = pos_of(e$genomeLocation, "end"),
        exon_id = e$id %||% NA_character_,
        stringsAsFactors = FALSE)))
    } else NULL
    list(
      chromosome = paste0("chr", gl$chromosome),
      strand = if (isTRUE(gl$reverseStrand)) "-" else "+",
      assembly = gl$assemblyName %||% NA_character_,
      ensembl_gene_id = gc$ensemblGeneId %||% NA_character_,
      ensembl_transcript_id = gc$ensemblTranscriptId %||% NA_character_,
      ensembl_translation_id = gc$ensemblTranslationId %||% NA_character_,
      exons = exons
    )
  })
  records <- Filter(Negate(is.null), records)
  if (length(records) == 0) {
    result$error <- "No genomic coordinates available"
    return(result)
  }
  seq_len_aa <- if (is.na(result$sequence)) NA_integer_ else nchar(result$sequence)
  matches <- vapply(records, function(r) {
    if (is.null(r$exons) || is.na(seq_len_aa)) return(FALSE)
    isTRUE(max(r$exons$protein_end, na.rm = TRUE) == seq_len_aa)
  }, logical(1))
  pick <- if (any(matches)) which(matches)[1] else 1L
  chosen <- records[[pick]]
  result[names(chosen)] <- chosen
  result$record_matches_sequence <- if (is.na(seq_len_aa)) NA else matches[pick]
  result$all_records <- records
  result$success <- TRUE
  result
}


#' Map a protein position to genomic coordinates
#'
#' Given a protein position and EBI coordinate data (from
#' \code{\link{query_ebi_coordinates}}), returns the genomic coordinates
#' of the codon (or of a run of residues). The calculation walks the CDS
#' nucleotides in transcript order (see
#' \code{\link{codon_genomic_positions}}), so it is exact for exons that
#' start part-way through a codon and for codons split across a
#' junction.
#'
#' @section Changed in 0.2.0:
#' Versions before 0.2.0 interpolated within each exon
#' (\code{exon_genome_start + 3 * (pos - exon_protein_start)}), which
#' ignores codon phase. On a real dataset (2,118 rescued mouse
#' phosphosites) only 48\% of the resulting codons translated to the
#' expected residue. Results from earlier versions should be
#' regenerated.
#'
#' @param protein_pos Integer. Amino acid position of the site of
#'   interest (for example the phosphosite).
#' @param ebi_coords List. Output from \code{\link{query_ebi_coordinates}}
#'   or \code{\link{parse_ebi_coordinates}}.
#' @param region_length Integer. Number of residues to map, starting at
#'   \code{protein_start}. Default \code{1} (single codon).
#' @param protein_start Integer. First residue of the region. Defaults to
#'   \code{protein_pos}.
#' @param first_phase Integer 0-2. Nucleotides of an incomplete first
#'   codon at the 5' end of the CDS; EBI does not report this, so the
#'   default is 0. \code{phase_consistent} in the result reports whether
#'   the EBI exon boundaries agree with the value used.
#'
#' @return \code{NULL} if the region is not in the CDS. Otherwise a list:
#' \describe{
#'   \item{chromosome, strand, assembly}{As in \code{ebi_coords}.}
#'   \item{segments}{Data frame with one row per exon piece of the
#'     region: \code{start}, \code{end}, \code{exon_id},
#'     \code{exon_rank} (CDS exon rank, 5' to 3'), \code{cds_nt_start},
#'     \code{cds_nt_end}.}
#'   \item{codon_nt_pos}{Integer vector of the 3 genomic positions of the
#'     \code{protein_pos} codon in transcript order (\code{NA} if
#'     \code{protein_pos} is outside the CDS).}
#'   \item{codon_split}{Logical; the \code{protein_pos} codon spans an
#'     exon junction.}
#'   \item{sequence_consistent}{Logical; copied from
#'     \code{ebi_coords$record_matches_sequence}. \code{FALSE} means
#'     the EBI transcript encodes a protein of another length than the
#'     UniProt sequence, so the residue number may point at the wrong
#'     codon; use \code{\link{rescue_by_gencode_window}} for such sites.}
#'   \item{phase_consistent}{Logical; every EBI exon's
#'     \code{protein_start} matches the residue implied by the cumulative
#'     CDS length. \code{FALSE} suggests a 5' partial codon or a
#'     non-CDS exon in the record; treat the result with caution.}
#'   \item{ensembl_transcript_id, ensembl_translation_id, ensembl_gene_id}{IDs.}
#' }
#'
#' @export
map_protein_pos_to_genome <- function(protein_pos,
                                      ebi_coords,
                                      region_length = 1,
                                      protein_start = protein_pos,
                                      first_phase = 0L) {

  if (!isTRUE(ebi_coords$success) || is.null(ebi_coords$exons)) return(NULL)

  exons <- ebi_coords$exons
  exons <- exons[!is.na(exons$genome_start) & !is.na(exons$genome_end), ,
                 drop = FALSE]
  if (nrow(exons) == 0) return(NULL)

  strand <- ebi_coords$strand
  protein_end <- protein_start + region_length - 1

  segs <- residue_range_segments(protein_start, protein_end,
                                 exons$genome_start, exons$genome_end,
                                 strand = strand, first_phase = first_phase,
                                 exon_id = exons$exon_id)
  if (nrow(segs) == 0) return(NULL)

  codon <- codon_genomic_positions(protein_pos, exons$genome_start,
                                   exons$genome_end, strand = strand,
                                   first_phase = first_phase)[1, ]
  codon_split <- if (anyNA(codon)) NA else abs(codon[3] - codon[1]) != 2

  list(
    chromosome = ebi_coords$chromosome,
    strand = strand,
    segments = segs,
    codon_nt_pos = unname(codon),
    codon_split = unname(codon_split),
    sequence_consistent = ebi_coords$record_matches_sequence %||% NA,
    phase_consistent = ebi_phase_consistent(ebi_coords, first_phase),
    ensembl_transcript_id = ebi_coords$ensembl_transcript_id,
    ensembl_translation_id = ebi_coords$ensembl_translation_id,
    ensembl_gene_id = ebi_coords$ensembl_gene_id,
    assembly = ebi_coords$assembly
  )
}


#' Check EBI exon boundaries against the cumulative CDS length
#'
#' Each EBI exon reports the residue range it encodes. With a correct
#' first phase, the residue containing the first nucleotide of every
#' exon equals that exon's \code{protein_start}. A mismatch means the
#' record has a partial first codon or a non-coding exon, and codon
#' positions from it may be shifted.
#'
#' @param ebi_coords List from \code{\link{query_ebi_coordinates}}.
#' @param first_phase Integer 0-2. Default 0.
#'
#' @return Logical (\code{NA} if the record has no usable exons).
#'
#' @export
ebi_phase_consistent <- function(ebi_coords, first_phase = 0L) {
  ex <- ebi_coords$exons
  if (is.null(ex) || nrow(ex) == 0) return(NA)
  ex <- ex[!is.na(ex$genome_start) & !is.na(ex$genome_end) &
             !is.na(ex$protein_start), , drop = FALSE]
  if (nrow(ex) == 0) return(NA)
  lay <- .cds_layout(ex$genome_start, ex$genome_end, ebi_coords$strand)
  # protein_start in transcript order (layout reorders; reorder ex to match)
  lo <- pmin(ex$genome_start, ex$genome_end)
  hi <- pmax(ex$genome_start, ex$genome_end)
  o <- if (identical(ebi_coords$strand, "-")) order(-hi) else order(lo)
  implied <- (lay$cum_start - 1L - first_phase) %/% 3L + 1L
  all(implied == ex$protein_start[o])
}
