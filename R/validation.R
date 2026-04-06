#' Sequence validation for phosphosite genomic mappings
#'
#' Functions to extract DNA from genomic coordinates, translate to protein,
#' and validate against expected peptide sequences. Supports exact matching,
#' similarity-based matching, and post-liftover validation.
#'
#' @name validation
NULL


#' Calculate sequence similarity via pairwise alignment
#'
#' Compares a translated amino acid sequence against an expected peptide
#' using either local or global alignment.
#'
#' @param translated Character. Translated amino acid sequence from
#'   genomic coordinates.
#' @param expected Character. Expected peptide sequence.
#' @param min_identity Numeric between 0 and 1. Minimum identity
#'   threshold for a similarity match. Default \code{0.8}.
#' @param alignment_type Character. \code{"local"} or \code{"global"}.
#'   Default \code{"local"}.
#' @param substitution_matrix Character. Substitution matrix name
#'   (e.g., \code{"BLOSUM62"}). Default \code{"BLOSUM62"}.
#'
#' @return A list with components:
#' \describe{
#'   \item{exact_match}{Logical. \code{TRUE} if sequences are identical.}
#'   \item{similarity_match}{Logical. \code{TRUE} if identity >= threshold.}
#'   \item{percent_identity}{Numeric. Proportion of identical residues.}
#'   \item{alignment_score}{Numeric. Alignment score.}
#'   \item{aligned_pattern}{Character. Aligned translated sequence.}
#'   \item{aligned_subject}{Character. Aligned expected sequence.}
#'   \item{alignment_error}{Character or \code{NA}. Error message if
#'     alignment failed.}
#' }
#'
#' @examples
#' \dontrun{
#' calculate_sequence_similarity("HRSRSRSPDIQAK", "HRSRSRSPDIQAK")
#' calculate_sequence_similarity("HRSRSRSPDIQAK", "HRSRSRAPDIQAK")
#' }
#'
#' @importFrom Biostrings AAString pairwiseAlignment pattern subject
#'   pid score
#' @export
calculate_sequence_similarity <- function(translated,
                                          expected,
                                          min_identity = 0.8,
                                          alignment_type = "local",
                                          substitution_matrix = "BLOSUM62") {

  # Handle empty sequences
  if (is.na(translated) || is.na(expected) ||
      nchar(translated) == 0 || nchar(expected) == 0) {
    return(list(
      exact_match = FALSE,
      similarity_match = FALSE,
      percent_identity = 0,
      alignment_score = 0,
      aligned_pattern = "",
      aligned_subject = "",
      alignment_error = "empty_sequence"
    ))
  }

  # Fast exact-match check

  if (identical(translated, expected)) {
    return(list(
      exact_match = TRUE,
      similarity_match = TRUE,
      percent_identity = 1.0,
      alignment_score = nchar(translated),
      aligned_pattern = translated,
      aligned_subject = expected,
      alignment_error = NA_character_
    ))
  }

  # Pairwise alignment
  tryCatch({
    alignment <- Biostrings::pairwiseAlignment(
      pattern = Biostrings::AAString(translated),
      subject = Biostrings::AAString(expected),
      type = alignment_type,
      substitutionMatrix = substitution_matrix,
      gapOpening = 10,
      gapExtension = 4
    )

    aligned_pattern <- as.character(Biostrings::pattern(alignment))
    aligned_subject <- as.character(Biostrings::subject(alignment))

    # Percent identity
    if (alignment_type == "local") {
      pattern_seq <- gsub("^-+|-+$", "", aligned_pattern)
      subject_seq <- gsub("^-+|-+$", "", aligned_subject)

      if (nchar(pattern_seq) > 0 && nchar(subject_seq) > 0) {
        min_len <- min(nchar(pattern_seq), nchar(subject_seq))
        if (min_len > 0) {
          matches <- sum(
            strsplit(pattern_seq, "")[[1]][seq_len(min_len)] ==
              strsplit(subject_seq, "")[[1]][seq_len(min_len)]
          )
          percent_id <- matches / min_len
        } else {
          percent_id <- 0
        }
      } else {
        percent_id <- 0
      }
    } else {
      percent_id <- Biostrings::pid(alignment, type = "PID1") / 100
    }

    similarity_match <- percent_id >= min_identity

    list(
      exact_match = FALSE,
      similarity_match = similarity_match,
      percent_identity = percent_id,
      alignment_score = Biostrings::score(alignment),
      aligned_pattern = aligned_pattern,
      aligned_subject = aligned_subject,
      alignment_error = NA_character_
    )

  }, error = function(e) {
    list(
      exact_match = FALSE,
      similarity_match = FALSE,
      percent_identity = 0,
      alignment_score = 0,
      aligned_pattern = "",
      aligned_subject = "",
      alignment_error = e$message
    )
  })
}


#' Extract and translate a genomic DNA sequence
#'
#' Given a GRanges object, extracts the DNA sequence from the reference
#' genome, concatenates multi-range intervals (respecting strand order),
#' and translates to protein.
#'
#' @param granges A \code{\link[GenomicRanges]{GRanges}} object with
#'   one or more ranges (e.g., for a split codon across exons).
#' @param genome A BSgenome object, or a character string naming the
#'   genome assembly. Supported shorthand names: \code{"mm9"},
#'   \code{"mm10"}, \code{"mm39"}, \code{"hg19"}, \code{"hg38"}.
#'
#' @return A list with:
#' \describe{
#'   \item{dna_sequence}{Concatenated DNA sequence.}
#'   \item{aa_sequence}{Translated amino acid sequence.}
#'   \item{dna_length}{Length of the DNA sequence.}
#'   \item{aa_length}{Length of the protein sequence.}
#' }
#'
#' @examples
#' \dontrun{
#' library(GenomicRanges)
#' gr <- GRanges("chr1", IRanges(100000, 100002), strand = "+")
#' result <- extract_and_translate(gr, "mm10")
#' result$aa_sequence
#' }
#'
#' @importFrom Biostrings getSeq DNAString translate
#' @importFrom GenomicRanges start strand
#' @export
extract_and_translate <- function(granges, genome) {

  genome_obj <- .resolve_genome(genome)

  # Extract DNA
  dna_seq <- Biostrings::getSeq(genome_obj, granges)

  # Handle multiple ranges: concatenate in correct order
  if (length(dna_seq) > 1) {
    if (as.character(GenomicRanges::strand(granges))[1] == "-") {
      dna_seq <- dna_seq[order(GenomicRanges::start(granges), decreasing = TRUE)]
    } else {
      dna_seq <- dna_seq[order(GenomicRanges::start(granges))]
    }
    dna_string <- paste(as.character(dna_seq), collapse = "")
  } else {
    dna_string <- as.character(dna_seq)
  }

  # Translate
  aa_translated <- as.character(
    Biostrings::translate(Biostrings::DNAString(dna_string))
  )

  list(
    dna_sequence = dna_string,
    aa_sequence = aa_translated,
    dna_length = nchar(dna_string),
    aa_length = nchar(aa_translated)
  )
}


#' Validate phosphosite genomic coordinates
#'
#' Checks whether genomic coordinates produce the expected peptide
#' sequence when extracted and translated.
#'
#' @param granges A \code{\link[GenomicRanges]{GRanges}} object.
#' @param expected_peptide Character. Expected amino acid sequence.
#'   Any \code{"x"} characters are stripped before comparison.
#' @param genome BSgenome object or genome name string.
#' @param allow_partial_matches Logical. Allow similarity-based matches.
#'   Default \code{FALSE}.
#' @param min_identity Numeric. Minimum sequence identity for partial
#'   matches (0--1). Default \code{0.8}.
#' @param alignment_type Character. \code{"local"} or \code{"global"}.
#'   Default \code{"local"}.
#' @param verbose Logical. Print detailed comparison to console.
#'   Default \code{FALSE}.
#'
#' @return A list with:
#' \describe{
#'   \item{valid}{Logical. Did the validation pass?}
#'   \item{match_type}{\code{"exact"}, \code{"similarity"}, or
#'     \code{"no_match"}.}
#'   \item{translated_sequence}{Translated amino acid sequence.}
#'   \item{expected_sequence}{Cleaned expected peptide.}
#'   \item{percent_identity}{Sequence identity (0--1).}
#'   \item{dna_sequence}{Extracted DNA sequence.}
#'   \item{dna_length}{DNA length.}
#'   \item{aa_length}{Protein length.}
#'   \item{granges}{Input GRanges.}
#'   \item{genome}{Genome name (if supplied as string).}
#'   \item{alignment_details}{Full output from
#'     \code{\link{calculate_sequence_similarity}}.}
#' }
#'
#' @examples
#' \dontrun{
#' result <- validate_phosphosite_coordinates(
#'   granges = my_granges,
#'   expected_peptide = "HRSRSRSPDIQAK",
#'   genome = "mm10"
#' )
#' result$valid
#' }
#'
#' @export
validate_phosphosite_coordinates <- function(granges,
                                             expected_peptide,
                                             genome,
                                             allow_partial_matches = FALSE,
                                             min_identity = 0.8,
                                             alignment_type = "local",
                                             verbose = FALSE) {

  seq_result <- extract_and_translate(granges, genome)
  clean_peptide <- gsub("x", "", expected_peptide)

  similarity <- calculate_sequence_similarity(
    translated = seq_result$aa_sequence,
    expected = clean_peptide,
    min_identity = min_identity,
    alignment_type = alignment_type
  )

  if (allow_partial_matches) {
    valid <- similarity$similarity_match
    match_type <- if (similarity$exact_match) "exact"
                  else if (similarity$similarity_match) "similarity"
                  else "no_match"
  } else {
    valid <- similarity$exact_match
    match_type <- if (similarity$exact_match) "exact" else "no_match"
  }

  result <- list(
    valid = valid,
    match_type = match_type,
    translated_sequence = seq_result$aa_sequence,
    expected_sequence = clean_peptide,
    percent_identity = similarity$percent_identity,
    dna_sequence = seq_result$dna_sequence,
    dna_length = seq_result$dna_length,
    aa_length = seq_result$aa_length,
    granges = granges,
    genome = if (is.character(genome)) genome else "custom",
    alignment_details = similarity
  )

  if (verbose) {
    cat("=== Sequence Validation ===\n")
    cat("Expected:   ", clean_peptide, "\n")
    cat("Translated: ", seq_result$aa_sequence, "\n")
    cat("Match type: ", match_type, "\n")
    cat("Identity:   ", round(similarity$percent_identity * 100, 1), "%\n")
    if (!similarity$exact_match && similarity$percent_identity > 0) {
      cat("Aligned pattern:  ", similarity$aligned_pattern, "\n")
      cat("Aligned subject:  ", similarity$aligned_subject, "\n")
    }
    cat("Valid: ", valid, "\n")
    cat("==========================\n")
  }

  result
}


#' Validate sequences after same-species liftover
#'
#' Compares extracted sequences from original and lifted genomic
#' coordinates to verify that the mapping is preserved.
#'
#' @param original_granges GRanges in the original genome build.
#' @param lifted_granges GRanges after liftover.
#' @param expected_peptide Expected peptide sequence.
#' @param original_genome Original genome name or BSgenome object.
#' @param lifted_genome Target genome name or BSgenome object.
#' @param verbose Logical. Print comparison details. Default \code{TRUE}.
#'
#' @return A list with:
#' \describe{
#'   \item{liftover_success}{Logical. Did the lifted coordinates pass?}
#'   \item{sequence_preserved}{Logical. Are the translated sequences
#'     identical between builds?}
#'   \item{original}{Validation result for original coordinates.}
#'   \item{lifted}{Validation result for lifted coordinates.}
#' }
#'
#' @examples
#' \dontrun{
#' validate_post_liftover(
#'   mm10_gr, mm39_gr, "HRSRSRSPDIQAK",
#'   original_genome = "mm10", lifted_genome = "mm39"
#' )
#' }
#'
#' @export
validate_post_liftover <- function(original_granges,
                                   lifted_granges,
                                   expected_peptide,
                                   original_genome,
                                   lifted_genome,
                                   verbose = TRUE) {

  original_result <- validate_phosphosite_coordinates(
    granges = original_granges,
    expected_peptide = expected_peptide,
    genome = original_genome,
    verbose = FALSE
  )

  lifted_result <- validate_phosphosite_coordinates(
    granges = lifted_granges,
    expected_peptide = expected_peptide,
    genome = lifted_genome,
    verbose = FALSE
  )

  liftover_success <- lifted_result$valid
  sequence_preserved <- identical(
    original_result$translated_sequence,
    lifted_result$translated_sequence
  )

  result <- list(
    liftover_success = liftover_success,
    sequence_preserved = sequence_preserved,
    original = original_result,
    lifted = lifted_result,
    original_genome = if (is.character(original_genome)) original_genome else "custom",
    lifted_genome = if (is.character(lifted_genome)) lifted_genome else "custom",
    expected_peptide = expected_peptide
  )

  if (verbose) {
    cat("=== Post-Liftover Validation ===\n")
    cat("Original genome: ", result$original_genome, "\n")
    cat("Lifted genome:   ", result$lifted_genome, "\n")
    cat("Expected:        ", expected_peptide, "\n\n")
    cat("Original valid: ", original_result$valid, "\n")
    cat("Original seq:   ", original_result$translated_sequence, "\n\n")
    cat("Lifted valid:   ", lifted_result$valid, "\n")
    cat("Lifted seq:     ", lifted_result$translated_sequence, "\n\n")
    cat("Sequence preserved: ", sequence_preserved, "\n")
    cat("Liftover success:   ", liftover_success, "\n")
    cat("================================\n")
  }

  result
}


#' Validate sequences after cross-species liftover
#'
#' Validates genomic coordinates after cross-species liftover (e.g.,
#' mouse to human), allowing for species-specific amino acid divergence.
#'
#' @param mouse_granges GRanges from mouse genome.
#' @param human_granges GRanges after liftover to human genome.
#' @param expected_peptide Expected peptide sequence (from mouse protein).
#' @param mouse_genome Mouse genome name or BSgenome object.
#' @param human_genome Human genome name or BSgenome object.
#' @param allow_divergence Logical. Accept sequence differences between
#'   species. Default \code{TRUE}.
#' @param min_identity Numeric. Minimum identity for cross-species
#'   match (0--1). Default \code{0.7}.
#' @param verbose Logical. Print detailed comparison. Default \code{TRUE}.
#'
#' @return A list with validation results for both species, including
#'   orthology assessment.
#'
#' @export
validate_cross_species_liftover <- function(mouse_granges,
                                            human_granges,
                                            expected_peptide,
                                            mouse_genome,
                                            human_genome,
                                            allow_divergence = TRUE,
                                            min_identity = 0.7,
                                            verbose = TRUE) {

  mouse_result <- validate_phosphosite_coordinates(
    granges = mouse_granges,
    expected_peptide = expected_peptide,
    genome = mouse_genome,
    allow_partial_matches = TRUE,
    min_identity = 0.8,
    verbose = FALSE
  )

  human_seq <- extract_and_translate(human_granges, human_genome)
  clean_peptide <- gsub("x", "", expected_peptide)

  human_to_mouse_similarity <- calculate_sequence_similarity(
    translated = human_seq$aa_sequence,
    expected = clean_peptide,
    min_identity = min_identity,
    alignment_type = "local"
  )

  if (mouse_result$valid) {
    mouse_to_human_similarity <- calculate_sequence_similarity(
      translated = mouse_result$translated_sequence,
      expected = human_seq$aa_sequence,
      min_identity = min_identity,
      alignment_type = "local"
    )
  } else {
    mouse_to_human_similarity <- list(
      exact_match = FALSE, similarity_match = FALSE,
      percent_identity = 0, alignment_score = 0
    )
  }

  if (allow_divergence) {
    liftover_valid <- human_to_mouse_similarity$similarity_match
  } else {
    liftover_valid <- human_to_mouse_similarity$exact_match
  }

  orthologous <- mouse_to_human_similarity$percent_identity >= min_identity

  result <- list(
    liftover_valid = liftover_valid,
    orthologous = orthologous,
    mouse_valid = mouse_result$valid,
    mouse_sequence = mouse_result$translated_sequence,
    human_sequence = human_seq$aa_sequence,
    expected_sequence = clean_peptide,
    mouse_identity = mouse_result$percent_identity,
    human_identity = human_to_mouse_similarity$percent_identity,
    cross_species_identity = mouse_to_human_similarity$percent_identity,
    mouse_genome = if (is.character(mouse_genome)) mouse_genome else "custom",
    human_genome = if (is.character(human_genome)) human_genome else "custom",
    mouse_granges = mouse_granges,
    human_granges = human_granges,
    human_to_mouse_alignment = human_to_mouse_similarity,
    mouse_to_human_alignment = mouse_to_human_similarity
  )

  if (verbose) {
    cat("=== Cross-Species Liftover Validation ===\n")
    cat("Mouse genome:  ", result$mouse_genome, "\n")
    cat("Human genome:  ", result$human_genome, "\n")
    cat("Expected:      ", clean_peptide, "\n\n")
    cat("Mouse valid:           ", mouse_result$valid, "\n")
    cat("Mouse sequence:        ", mouse_result$translated_sequence, "\n")
    cat("Mouse identity:        ", round(mouse_result$percent_identity * 100, 1), "%\n\n")
    cat("Human sequence:        ", human_seq$aa_sequence, "\n")
    cat("Human identity:        ", round(human_to_mouse_similarity$percent_identity * 100, 1), "%\n")
    cat("Mouse-Human identity:  ", round(mouse_to_human_similarity$percent_identity * 100, 1), "%\n\n")
    cat("Orthologous (", min_identity, " threshold): ", orthologous, "\n", sep = "")
    cat("Liftover valid:                  ", liftover_valid, "\n")
    cat("=========================================\n")
  }

  result
}


# Internal: resolve genome argument to BSgenome object
.resolve_genome <- function(genome) {
  if (is.character(genome)) {
    genome_pkg <- switch(
      genome,
      "mm9"  = "BSgenome.Mmusculus.UCSC.mm9",
      "mm10" = "BSgenome.Mmusculus.UCSC.mm10",
      "mm39" = "BSgenome.Mmusculus.UCSC.mm39",
      "hg19" = "BSgenome.Hsapiens.UCSC.hg19",
      "hg38" = "BSgenome.Hsapiens.UCSC.hg38",
      stop("Unknown genome shorthand: '", genome,
           "'. Use a BSgenome object or one of: mm9, mm10, mm39, hg19, hg38")
    )

    if (!requireNamespace(genome_pkg, quietly = TRUE)) {
      stop("Package '", genome_pkg, "' is required.\n",
           "Install with: BiocManager::install('", genome_pkg, "')")
    }

    get(genome_pkg, envir = asNamespace(genome_pkg))
  } else {
    # Assume it is already a BSgenome object
    genome
  }
}
