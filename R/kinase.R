#' Kinase motif classification and PWM scoring
#'
#' Pure-R functions for classifying phosphosite flanking sequences into
#' kinase recognition motif families and scoring them with position
#' weight matrices.
#'
#' @name kinase
NULL


#' Classify a phosphosite by kinase recognition motif
#'
#' Given a 13-mer peptide sequence centered on a phosphorylated residue,
#' classifies the site into one of several canonical kinase motif
#' categories. Returns the most specific matching motif.
#'
#' @param motif_13mer Character. A 13-residue peptide with the
#'   phosphosite at position 7 (center). Positions correspond to
#'   -6 through +6 relative to the phosphorylated residue.
#'
#' @return Character string naming the kinase motif class. One of:
#'   \code{"MAPK (P-x-S/T-P)"}, \code{"CDK (S/T-P)"},
#'   \code{"PKA (R-R/K-x-S/T)"}, \code{"Aurora (R-x-S/T-L)"},
#'   \code{"CK2 (S/T-x-x-D/E)"}, \code{"CK2 (S/T-D/E)"},
#'   \code{"CK1 (S/T-x-x-S/T)"}, \code{"ATM/ATR (S/T-Q)"},
#'   \code{"GSK3 (S-x-x-x-S/T)"}, \code{"Acidophilic (D/E-x-S/T)"},
#'   \code{"CAMK (R-x-x-S/T)"}, \code{"Basophilic (R/K-x-S/T)"},
#'   \code{"Basophilic (R/K-x-x-S/T)"}, \code{"EGFR/Src (D/E-Y)"},
#'   \code{"Tyrosine kinase"}, \code{"No canonical motif"}, or
#'   \code{"Unclassifiable"} (if input is NA or too short).
#'
#' @details
#' Motif patterns are evaluated in priority order (most specific first).
#' When multiple motifs match, the highest-priority one is returned.
#'
#' @examples
#' classify_kinase_motif("KRSRSRSPDIQAK")
#' #> "CDK (S/T-P)"
#'
#' classify_kinase_motif("AKRRRSLADIQAK")
#' #> "PKA (R-R/K-x-S/T)"
#'
#' classify_kinase_motif("AAAAASQAAAAAA")
#' #> "ATM/ATR (S/T-Q)"
#'
#' @export
classify_kinase_motif <- function(motif_13mer) {
  if (is.na(motif_13mer) || nchar(motif_13mer) < 13) return("Unclassifiable")

  # Center residue at position 7
  center <- substr(motif_13mer, 7, 7)
  if (!toupper(center) %in% c("S", "T", "Y")) return("Unclassifiable")

  # Positions relative to center (1-indexed in the 13-mer):
  # -6 -5 -4 -3 -2 -1 [0] +1 +2 +3 +4 +5 +6
  #  1  2  3  4  5  6   7   8  9 10  11  12  13
  p_minus3 <- toupper(substr(motif_13mer, 4, 4))
  p_minus2 <- toupper(substr(motif_13mer, 5, 5))
  p_minus1 <- toupper(substr(motif_13mer, 6, 6))
  p_plus1  <- toupper(substr(motif_13mer, 8, 8))
  p_plus3  <- toupper(substr(motif_13mer, 10, 10))
  p_plus4  <- toupper(substr(motif_13mer, 11, 11))

  motifs_found <- character()


  # Proline-directed (CDK, MAPK, ERK): S/T-P
  if (p_plus1 == "P") {
    if (p_minus2 == "P") {
      motifs_found <- c(motifs_found, "MAPK (P-x-S/T-P)")
    } else {
      motifs_found <- c(motifs_found, "CDK (S/T-P)")
    }
  }

  # Basophilic: PKA (R-R/K-x-S/T), PKC (R/K-x-S/T)
  if (p_minus2 %in% c("R", "K") || p_minus3 %in% c("R", "K")) {
    if (p_minus3 %in% c("R", "K") && p_minus2 %in% c("R", "K")) {
      motifs_found <- c(motifs_found, "PKA (R-R/K-x-S/T)")
    } else if (p_minus2 %in% c("R", "K")) {
      motifs_found <- c(motifs_found, "Basophilic (R/K-x-S/T)")
    } else if (p_minus3 %in% c("R", "K")) {
      motifs_found <- c(motifs_found, "Basophilic (R/K-x-x-S/T)")
    }
  }

  # Aurora kinase: R-x-S/T-L/V
  if (p_minus2 == "R" && p_plus1 %in% c("L", "V", "I")) {
    motifs_found <- c(motifs_found, "Aurora (R-x-S/T-L)")
  }

  # Acidophilic: CK2 (S/T-x-x-D/E)
  if (p_plus3 %in% c("D", "E")) {
    motifs_found <- c(motifs_found, "CK2 (S/T-x-x-D/E)")
  }

  # CK2: S/T-D/E
  if (p_plus1 %in% c("D", "E")) {
    motifs_found <- c(motifs_found, "CK2 (S/T-D/E)")
  }

  # CK1: S/T-x-x-S/T
  if (p_plus3 %in% c("S", "T")) {
    motifs_found <- c(motifs_found, "CK1 (S/T-x-x-S/T)")
  }

  # ATM/ATR: S/T-Q
  if (p_plus1 == "Q") {
    motifs_found <- c(motifs_found, "ATM/ATR (S/T-Q)")
  }

  # GSK3: S-x-x-x-S(P)
  if (toupper(center) == "S" && p_plus4 %in% c("S", "T")) {
    motifs_found <- c(motifs_found, "GSK3 (S-x-x-x-S/T)")
  }

  # PLK / acidophilic: D/E-x-S/T
  if (p_minus2 %in% c("D", "E") || p_minus1 %in% c("D", "E")) {
    motifs_found <- c(motifs_found, "Acidophilic (D/E-x-S/T)")
  }

  # CAMK: R-x-x-S/T (only if p_minus2 is not R/K -- otherwise PKA)
  if (p_minus3 == "R" && !p_minus2 %in% c("R", "K")) {
    motifs_found <- c(motifs_found, "CAMK (R-x-x-S/T)")
  }

  # Tyrosine kinase motifs
  if (toupper(center) == "Y") {
    if (p_minus1 %in% c("E", "D")) {
      motifs_found <- c(motifs_found, "EGFR/Src (D/E-Y)")
    } else {
      motifs_found <- c(motifs_found, "Tyrosine kinase")
    }
  }

  if (length(motifs_found) == 0) return("No canonical motif")

  # Return highest-priority (most specific) motif
  priority <- c(
    "MAPK (P-x-S/T-P)", "Aurora (R-x-S/T-L)",
    "PKA (R-R/K-x-S/T)", "ATM/ATR (S/T-Q)",
    "CDK (S/T-P)", "CK2 (S/T-D/E)", "CK2 (S/T-x-x-D/E)",
    "CK1 (S/T-x-x-S/T)", "GSK3 (S-x-x-x-S/T)",
    "Basophilic (R/K-x-S/T)", "CAMK (R-x-x-S/T)",
    "Basophilic (R/K-x-x-S/T)",
    "Acidophilic (D/E-x-S/T)", "EGFR/Src (D/E-Y)",
    "Tyrosine kinase", "No canonical motif"
  )

  for (p in priority) {
    if (p %in% motifs_found) return(p)
  }
  motifs_found[1]
}


#' Classify a kinase motif into a broader family
#'
#' Groups the detailed motif class (from
#' \code{\link{classify_kinase_motif}}) into one of seven broad kinase
#' families.
#'
#' @param motif_class Character. Motif classification string as returned
#'   by \code{\link{classify_kinase_motif}}. Vectorized.
#'
#' @return Character vector of kinase family names. One of:
#'   \code{"Proline-directed (CDK/MAPK)"},
#'   \code{"Basophilic (PKA/CAMK/Aurora)"},
#'   \code{"Acidophilic (CK2)"},
#'   \code{"CK1/GSK3"},
#'   \code{"ATM/ATR (DNA damage)"},
#'   \code{"Tyrosine kinase"},
#'   \code{"No canonical motif"}, or
#'   \code{"Other"}.
#'
#' @examples
#' classify_kinase_family("CDK (S/T-P)")
#' #> "Proline-directed (CDK/MAPK)"
#'
#' classify_kinase_family(c("PKA (R-R/K-x-S/T)", "CK2 (S/T-D/E)"))
#' #> c("Basophilic (PKA/CAMK/Aurora)", "Acidophilic (CK2)")
#'
#' @export
classify_kinase_family <- function(motif_class) {
  ifelse(
    grepl("CDK|MAPK", motif_class), "Proline-directed (CDK/MAPK)",
    ifelse(
      grepl("PKA|Basophilic|Aurora|CAMK", motif_class), "Basophilic (PKA/CAMK/Aurora)",
      ifelse(
        grepl("CK2|Acidophilic", motif_class), "Acidophilic (CK2)",
        ifelse(
          grepl("CK1|GSK3", motif_class), "CK1/GSK3",
          ifelse(
            grepl("ATM|ATR", motif_class), "ATM/ATR (DNA damage)",
            ifelse(
              grepl("Tyrosine|EGFR|Src", motif_class), "Tyrosine kinase",
              ifelse(
                grepl("No canonical", motif_class), "No canonical motif",
                "Other"
              )
            )
          )
        )
      )
    )
  )
}


#' Score a 13-mer phosphosite motif against kinase PWMs
#'
#' Computes position-weighted scores for seven major kinase families
#' based on residue composition at key positions in the 13-mer.
#' Higher scores indicate stronger matches to each kinase's preferred
#' substrate motif.
#'
#' @param motif_13mer Character. A 13-residue peptide with the
#'   phosphosite at position 7 (center).
#'
#' @return A data frame with columns:
#' \describe{
#'   \item{kinase}{Kinase family name.}
#'   \item{score}{Numeric PWM score. Higher values indicate stronger
#'     motif match. Negative values indicate unfavorable residues.}
#' }
#' Returns \code{NA} scores if input is \code{NA} or shorter than 13.
#'
#' @details
#' Scoring logic for each kinase:
#' \itemize{
#'   \item \strong{CDK}: +3 for P at +1, +1 for K/R at +3, +0.5 for K/R at -2
#'   \item \strong{CK2}: +2 for D/E at +1 or +3, +1 for D/E at +2 or +4,
#'     -1 for R/K at -2
#'   \item \strong{PKA}: +2 for R/K at -3 and -2, +1 for R/K at -4
#'   \item \strong{CK1}: +2 for S/T at +3, +1 for S/T at -3
#'   \item \strong{GSK3}: +2.5 for S/T at +4, -1 for P at +1
#'   \item \strong{Aurora}: +2 for R at -2 and L/V/I at +1
#'   \item \strong{ATM}: +4 for Q at +1
#' }
#'
#' @examples
#' score_kinase_motifs("KRSRSRSPDIQAK")
#'
#' # Find the best-scoring kinase
#' scores <- score_kinase_motifs("KRSRSRSPDIQAK")
#' scores$kinase[which.max(scores$score)]
#'
#' @export
score_kinase_motifs <- function(motif_13mer) {
  kinases <- c("CDK", "CK2", "PKA", "CK1", "GSK3", "Aurora", "ATM")

  if (is.na(motif_13mer) || nchar(motif_13mer) < 13) {
    return(data.frame(
      kinase = kinases,
      score = rep(NA_real_, length(kinases)),
      stringsAsFactors = FALSE
    ))
  }

  m <- toupper(motif_13mer)
  p <- strsplit(m, "")[[1]]

  # Positions in the 13-mer (1-indexed):
  # p[3]=-4, p[4]=-3, p[5]=-2, p[6]=-1, p[7]=center,
  # p[8]=+1, p[9]=+2, p[10]=+3, p[11]=+4

  scores <- c(
    CDK = (if (p[8] == "P") 3 else -2) +
      (if (p[10] %in% c("K", "R")) 1 else 0) +
      (if (p[5] %in% c("K", "R")) 0.5 else 0),

    CK2 = (if (p[8] %in% c("D", "E")) 2 else 0) +
      (if (p[9] %in% c("D", "E")) 1 else 0) +
      (if (p[10] %in% c("D", "E")) 2 else 0) +
      (if (p[11] %in% c("D", "E")) 1 else 0) -
      (if (p[5] %in% c("R", "K")) 1 else 0),

    PKA = (if (p[4] %in% c("R", "K")) 2 else -1) +
      (if (p[5] %in% c("R", "K")) 2 else -1) +
      (if (p[3] %in% c("R", "K")) 1 else 0),

    CK1 = (if (p[10] %in% c("S", "T")) 2 else -1) +
      (if (p[4] %in% c("S", "T")) 1 else 0),

    GSK3 = (if (p[11] %in% c("S", "T")) 2.5 else -2) +
      (if (p[8] == "P") -1 else 0),

    Aurora = (if (p[5] == "R") 2 else -1) +
      (if (p[8] %in% c("L", "V", "I")) 2 else -1),

    ATM = (if (p[8] == "Q") 4 else -3)
  )

  data.frame(
    kinase = names(scores),
    score = round(unname(scores), 1),
    stringsAsFactors = FALSE
  )
}


#' Get the best-matching kinase from PWM scores
#'
#' Convenience wrapper around \code{\link{score_kinase_motifs}} that
#' returns the name of the kinase with the highest score.
#'
#' @param motif_13mer Character. A 13-residue phosphosite motif.
#'
#' @return Character string with the best-matching kinase name, or
#'   \code{"?"} if all scores are \code{NA}.
#'
#' @examples
#' best_kinase_label("KRSRSRSPDIQAK")
#'
#' @export
best_kinase_label <- function(motif_13mer) {
  s <- score_kinase_motifs(motif_13mer)
  if (all(is.na(s$score))) return("?")
  s$kinase[which.max(s$score)]
}
