#' Cross-species ortholog phosphosite mapping
#'
#' Aligns orthologous protein sequences between species (e.g., mouse
#' and human) and builds a residue-level position map to determine
#' which phosphosites are conserved.
#'
#' @name orthologs
NULL


#' Map residue positions between orthologous proteins
#'
#' Performs a global pairwise alignment of two protein sequences and
#' returns a residue-by-residue position map. This allows translating
#' a phosphosite position from one species to the corresponding
#' position in the ortholog.
#'
#' @param query_seq Character. Full protein sequence of the query
#'   species (e.g., mouse).
#' @param subject_seq Character. Full protein sequence of the subject
#'   species (e.g., human).
#' @param substitution_matrix Character. Substitution matrix name.
#'   Default \code{"BLOSUM62"}.
#' @param gap_opening Numeric. Gap opening penalty. Default \code{10}.
#' @param gap_extension Numeric. Gap extension penalty. Default \code{4}.
#'
#' @return A list with:
#' \describe{
#'   \item{residue_map}{A data frame with columns:
#'     \code{query_pos} (integer position in query, \code{NA} if gap),
#'     \code{query_aa} (amino acid in query),
#'     \code{subject_pos} (integer position in subject, \code{NA} if gap),
#'     \code{subject_aa} (amino acid in subject),
#'     \code{identical} (logical, \code{TRUE} if both are aligned and
#'     identical).}
#'   \item{pct_identity}{Numeric. Percent identity over aligned
#'     (non-gap) positions.}
#'   \item{query_len}{Integer. Length of query sequence.}
#'   \item{subject_len}{Integer. Length of subject sequence.}
#'   \item{score}{Numeric. Alignment score.}
#' }
#' Returns \code{NULL} if either sequence is \code{NA} or empty.
#'
#' @details
#' Uses \code{Biostrings::pairwiseAlignment()} with global alignment
#' (Needleman-Wunsch). The resulting residue map can be filtered to
#' find the subject-species position corresponding to any query-species
#' position:
#'
#' \preformatted{
#' # Find human position for mouse residue 150
#' aln <- map_ortholog_residues(mouse_seq, human_seq)
#' aln$residue_map[aln$residue_map$query_pos == 150, "subject_pos"]
#' }
#'
#' @examples
#' \dontrun{
#' # Requires pwalign or Biostrings
#' mouse_seq <- fetch_uniprot_fasta("Q9WV60")
#' human_seq <- fetch_uniprot_fasta("P12345")
#' aln <- map_ortholog_residues(mouse_seq, human_seq)
#' cat("Identity:", round(aln$pct_identity, 1), "%\n")
#'
#' # Look up position 200 in mouse -> human
#' aln$residue_map[aln$residue_map$query_pos == 200, ]
#' }
#'
#' @importFrom Biostrings AAString pairwiseAlignment alignedPattern
#'   alignedSubject score
#' @export
map_ortholog_residues <- function(query_seq,
                                  subject_seq,
                                  substitution_matrix = "BLOSUM62",
                                  gap_opening = 10,
                                  gap_extension = 4) {

  if (is.na(query_seq) || is.na(subject_seq) ||
      nchar(query_seq) == 0 || nchar(subject_seq) == 0) {
    return(NULL)
  }

  query_aa <- Biostrings::AAString(query_seq)
  subject_aa <- Biostrings::AAString(subject_seq)

  aln <- Biostrings::pairwiseAlignment(
    query_aa, subject_aa,
    substitutionMatrix = substitution_matrix,
    type = "global",
    gapOpening = gap_opening,
    gapExtension = gap_extension
  )

  # Extract aligned sequences
  aln_query <- as.character(Biostrings::alignedPattern(aln))
  aln_subject <- as.character(Biostrings::alignedSubject(aln))
  chars_q <- strsplit(aln_query, "")[[1]]
  chars_s <- strsplit(aln_subject, "")[[1]]

  # Walk through alignment to build position map
  query_pos <- 0L
  subject_pos <- 0L

  rows <- vector("list", length(chars_q))
  for (i in seq_along(chars_q)) {
    q <- chars_q[i]
    s <- chars_s[i]
    q_is_gap <- (q == "-")
    s_is_gap <- (s == "-")

    if (!q_is_gap) query_pos <- query_pos + 1L
    if (!s_is_gap) subject_pos <- subject_pos + 1L

    rows[[i]] <- data.frame(
      query_pos = if (!q_is_gap) query_pos else NA_integer_,
      query_aa = if (!q_is_gap) q else NA_character_,
      subject_pos = if (!s_is_gap) subject_pos else NA_integer_,
      subject_aa = if (!s_is_gap) s else NA_character_,
      identical = (!q_is_gap && !s_is_gap && q == s),
      stringsAsFactors = FALSE
    )
  }

  residue_map <- do.call(rbind, rows)

  # Overall identity
  n_aligned <- sum(!is.na(residue_map$query_pos) &
                     !is.na(residue_map$subject_pos))
  n_identical <- sum(residue_map$identical, na.rm = TRUE)
  pct_identity <- if (n_aligned > 0) 100 * n_identical / n_aligned else 0

  list(
    residue_map = residue_map,
    pct_identity = pct_identity,
    query_len = nchar(query_seq),
    subject_len = nchar(subject_seq),
    score = Biostrings::score(aln)
  )
}


#' Look up the ortholog position for a single residue
#'
#' Convenience function that extracts the subject-species position
#' corresponding to a given query-species position from a residue map.
#'
#' @param residue_map Data frame. The \code{residue_map} component
#'   from \code{\link{map_ortholog_residues}}.
#' @param query_position Integer. Position in the query protein.
#'
#' @return A list with:
#' \describe{
#'   \item{query_pos}{Input position.}
#'   \item{query_aa}{Amino acid at that position in the query.}
#'   \item{subject_pos}{Corresponding position in the subject, or
#'     \code{NA} if the position maps to a gap.}
#'   \item{subject_aa}{Amino acid at the subject position, or
#'     \code{NA}.}
#'   \item{identical}{Logical. Are the residues identical?}
#'   \item{found}{Logical. Was the query position found in the map?}
#' }
#'
#' @examples
#' \dontrun{
#' aln <- map_ortholog_residues(mouse_seq, human_seq)
#' lookup_ortholog_position(aln$residue_map, 150)
#' }
#'
#' @export
lookup_ortholog_position <- function(residue_map, query_position) {
  match_row <- residue_map[
    !is.na(residue_map$query_pos) & residue_map$query_pos == query_position,
  ]

  if (nrow(match_row) == 0) {
    return(list(
      query_pos = query_position,
      query_aa = NA_character_,
      subject_pos = NA_integer_,
      subject_aa = NA_character_,
      identical = FALSE,
      found = FALSE
    ))
  }

  list(
    query_pos = query_position,
    query_aa = match_row$query_aa[1],
    subject_pos = match_row$subject_pos[1],
    subject_aa = match_row$subject_aa[1],
    identical = match_row$identical[1],
    found = TRUE
  )
}


#' Batch map phosphosite positions to ortholog
#'
#' Given a vector of query-species phosphosite positions and a
#' precomputed residue map, returns a data frame of corresponding
#' subject-species positions with conservation status.
#'
#' @param residue_map Data frame. The \code{residue_map} component
#'   from \code{\link{map_ortholog_residues}}.
#' @param positions Integer vector. Positions in the query protein.
#'
#' @return A data frame with columns: \code{query_pos}, \code{query_aa},
#'   \code{subject_pos}, \code{subject_aa}, \code{identical},
#'   \code{found}.
#'
#' @examples
#' \dontrun{
#' aln <- map_ortholog_residues(mouse_seq, human_seq)
#' batch_lookup_ortholog_positions(aln$residue_map, c(100, 200, 300))
#' }
#'
#' @export
batch_lookup_ortholog_positions <- function(residue_map, positions) {
  results <- lapply(positions, function(pos) {
    r <- lookup_ortholog_position(residue_map, pos)
    as.data.frame(r, stringsAsFactors = FALSE)
  })

  do.call(rbind, results)
}
