#' UniProt API utilities for phosphosite rescue mapping
#'
#' Functions for resolving UniProt accessions, fetching protein sequences,
#' searching for peptides within sequences, and obtaining genomic
#' coordinates from the EBI Proteins API.
#'
#' @name uniprot
NULL

# Null-coalescing operator (internal)
`%||%` <- function(x, alt) if (is.null(x)) alt else x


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

  seqs <- setNames(character(length(unique_ids)), unique_ids)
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
#' Retrieves genomic coordinates (chromosome, strand, exon boundaries)
#' for a protein from the EBI Proteins API. Returns CDS exon mappings
#' that relate protein positions to genomic positions.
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
#'   \item{exons}{Data frame of exon coordinates with columns:
#'     \code{protein_start}, \code{protein_end}, \code{genome_start},
#'     \code{genome_end}, \code{exon_id}.}
#'   \item{error}{Error message or \code{NA}.}
#' }
#'
#' @importFrom httr GET add_headers timeout status_code content
#' @importFrom jsonlite fromJSON
#' @export
query_ebi_coordinates <- function(uniprot_id, timeout = 30) {
  url <- paste0("https://www.ebi.ac.uk/proteins/api/coordinates/", uniprot_id)

  result <- list(
    success = FALSE,
    sequence = NA_character_,
    chromosome = NA_character_,
    strand = NA_character_,
    assembly = NA_character_,
    ensembl_gene_id = NA_character_,
    ensembl_transcript_id = NA_character_,
    ensembl_translation_id = NA_character_,
    exons = NULL,
    error = NA_character_
  )

  tryCatch({
    resp <- httr::GET(url, httr::add_headers(Accept = "application/json"),
                      httr::timeout(timeout))

    if (httr::status_code(resp) != 200) {
      result$error <- paste("HTTP", httr::status_code(resp))
      return(result)
    }

    data <- httr::content(resp, as = "text", encoding = "UTF-8")
    parsed <- jsonlite::fromJSON(data, flatten = FALSE)

    result$sequence <- parsed$sequence %||% NA_character_

    gc <- parsed$gnCoordinate
    if (is.null(gc)) {
      result$error <- "No genomic coordinates available"
      return(result)
    }

    # Normalize gnCoordinate (may be data.frame or list)
    if (is.data.frame(gc)) {
      if (nrow(gc) == 0) {
        result$error <- "No genomic coordinates available"
        return(result)
      }
      entry_gene <- gc$ensemblGeneId[1]
      entry_tx <- gc$ensemblTranscriptId[1]
      entry_tl <- gc$ensemblTranslationId[1]
      gl <- gc$genomicLocation
      if (is.data.frame(gl)) {
        gl_row <- gl[1, ]
        chrom <- gl_row$chromosome
        rev_strand <- gl_row$reverseStrand
        assembly <- gl_row$assemblyName
        exons_raw <- gl_row$exon
        if (is.list(exons_raw) && !is.data.frame(exons_raw)) {
          exons_raw <- exons_raw[[1]]
        }
      } else {
        gl_row <- gl[[1]]
        chrom <- gl_row$chromosome
        rev_strand <- gl_row$reverseStrand
        assembly <- gl_row$assemblyName
        exons_raw <- gl_row$exon
      }
    } else {
      if (length(gc) == 0) {
        result$error <- "No genomic coordinates available"
        return(result)
      }
      entry_item <- gc[[1]]
      entry_gene <- entry_item$ensemblGeneId
      entry_tx <- entry_item$ensemblTranscriptId
      entry_tl <- entry_item$ensemblTranslationId
      gl_row <- entry_item$genomicLocation
      chrom <- gl_row$chromosome
      rev_strand <- gl_row$reverseStrand
      assembly <- gl_row$assemblyName
      exons_raw <- gl_row$exon
    }

    result$ensembl_gene_id <- entry_gene %||% NA_character_
    result$ensembl_transcript_id <- entry_tx %||% NA_character_
    result$ensembl_translation_id <- entry_tl %||% NA_character_

    if (is.null(chrom)) {
      result$error <- "No genomic location in coordinates"
      return(result)
    }

    result$chromosome <- paste0("chr", chrom)
    result$strand <- if (isTRUE(rev_strand)) "-" else "+"
    result$assembly <- assembly %||% NA_character_

    # Parse exons
    if (!is.null(exons_raw) && length(exons_raw) > 0) {
      safe_pos <- function(loc, which_end) {
        if (is.data.frame(loc)) {
          val <- loc[[which_end]]
          if (is.data.frame(val)) return(val$position[1])
          if (is.list(val)) return(val[[1]]$position %||% val[[1]])
          return(val[1])
        }
        val <- loc[[which_end]]
        if (is.list(val)) return(val$position %||% val[[1]])
        val
      }

      if (is.data.frame(exons_raw)) {
        exon_list <- lapply(seq_len(nrow(exons_raw)), function(j) {
          row_j <- exons_raw[j, ]
          data.frame(
            protein_start = safe_pos(row_j$proteinLocation, "begin"),
            protein_end = safe_pos(row_j$proteinLocation, "end"),
            genome_start = safe_pos(row_j$genomeLocation, "begin"),
            genome_end = safe_pos(row_j$genomeLocation, "end"),
            exon_id = row_j$id %||% NA_character_,
            stringsAsFactors = FALSE
          )
        })
        result$exons <- do.call(rbind, exon_list)
      } else {
        exon_list <- lapply(exons_raw, function(ex) {
          data.frame(
            protein_start = safe_pos(ex$proteinLocation, "begin"),
            protein_end = safe_pos(ex$proteinLocation, "end"),
            genome_start = safe_pos(ex$genomeLocation, "begin"),
            genome_end = safe_pos(ex$genomeLocation, "end"),
            exon_id = ex$id %||% NA_character_,
            stringsAsFactors = FALSE
          )
        })
        result$exons <- do.call(rbind, exon_list)
      }
    }

    result$success <- TRUE

  }, error = function(e) {
    result$error <<- e$message
  })

  result
}


#' Map a protein position to genomic coordinates
#'
#' Given a protein position and EBI coordinate data (from
#' \code{\link{query_ebi_coordinates}}), calculates the corresponding
#' genomic coordinates by interpolating within CDS exons.
#'
#' @param protein_pos Integer. Amino acid position in the protein.
#' @param ebi_coords List. Output from \code{\link{query_ebi_coordinates}}.
#' @param region_length Integer. Number of amino acids to map.
#'   Default \code{1} (single codon).
#' @param protein_start Integer. Start AA position for the region.
#'   Defaults to \code{protein_pos}.
#'
#' @return A list with \code{chromosome}, \code{strand}, \code{segments}
#'   (data frame of genomic start/end/exon), \code{ensembl_transcript_id},
#'   \code{ensembl_translation_id}, \code{ensembl_gene_id},
#'   \code{assembly}. Returns \code{NULL} if the position is not
#'   mappable.
#'
#' @export
map_protein_pos_to_genome <- function(protein_pos,
                                      ebi_coords,
                                      region_length = 1,
                                      protein_start = protein_pos) {

  if (!ebi_coords$success || is.null(ebi_coords$exons)) return(NULL)

  exons <- ebi_coords$exons
  exons <- exons[!is.na(exons$protein_start) & !is.na(exons$protein_end) &
                   !is.na(exons$genome_start) & !is.na(exons$genome_end), ,
                 drop = FALSE]
  if (nrow(exons) == 0) return(NULL)

  strand <- ebi_coords$strand
  protein_end <- protein_start + region_length - 1

  # Find overlapping exons
  overlapping <- exons[exons$protein_start <= protein_end &
                         exons$protein_end >= protein_start, , drop = FALSE]
  if (nrow(overlapping) == 0) return(NULL)

  # Compute genomic coordinates for each overlapping segment
  segments <- lapply(seq_len(nrow(overlapping)), function(i) {
    ex <- overlapping[i, ]
    clip_prot_start <- max(protein_start, ex$protein_start)
    clip_prot_end <- min(protein_end, ex$protein_end)

    offset_start <- clip_prot_start - ex$protein_start
    offset_end <- clip_prot_end - ex$protein_start

    exon_genome_min <- min(ex$genome_start, ex$genome_end)
    exon_genome_max <- max(ex$genome_start, ex$genome_end)

    if (strand == "+") {
      seg_start <- exon_genome_min + (offset_start * 3)
      seg_end <- exon_genome_min + ((offset_end + 1) * 3) - 1
    } else {
      seg_end <- exon_genome_max - (offset_start * 3)
      seg_start <- exon_genome_max - ((offset_end + 1) * 3) + 1
    }

    data.frame(start = seg_start, end = seg_end,
               exon_id = ex$exon_id, exon_rank = i,
               stringsAsFactors = FALSE)
  })

  segments_df <- do.call(rbind, segments)
  segments_df <- segments_df[!is.na(segments_df$start) &
                               !is.na(segments_df$end), , drop = FALSE]
  if (nrow(segments_df) == 0) return(NULL)

  list(
    chromosome = ebi_coords$chromosome,
    strand = strand,
    segments = segments_df,
    ensembl_transcript_id = ebi_coords$ensembl_transcript_id,
    ensembl_translation_id = ebi_coords$ensembl_translation_id,
    ensembl_gene_id = ebi_coords$ensembl_gene_id,
    assembly = ebi_coords$assembly
  )
}
