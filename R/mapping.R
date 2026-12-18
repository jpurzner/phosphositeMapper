#' Core protein-to-genomic coordinate mapping
#'
#' Maps phosphosite positions from protein coordinates to genomic coordinates
#' using Ensembl annotations and BSgenome sequences.
#'
#' @name mapping
NULL

#' Map a protein phosphosite to genomic coordinates
#'
#' Given a UniProt or Ensembl protein ID and a phosphosite position,
#' returns the genomic coordinates of the phosphorylated residue (and
#' optionally the surrounding peptide).
#'
#' @param protein_id UniProt accession or Ensembl protein ID.
#' @param phosphosite Integer amino acid position in the protein.
#' @param peptide_sequence Optional peptide sequence centered on the
#'   phosphosite. If provided, the full peptide is mapped and validated.
#' @param use_uniprot Logical. If \code{TRUE} (default), treat
#'   \code{protein_id} as a UniProt accession and resolve to Ensembl
#'   protein ID via the annotation database. Set to \code{FALSE} to
#'   pass an Ensembl protein ID directly.
#' @param genome_version Character string specifying the genome assembly.
#'   Must be a key returned by \code{\link{get_available_genomes}}.
#'   Defaults to \code{"mm10"}.
#' @param genome_configs Optional named list of genome configuration
#'   lists. Each entry must contain \code{bsgenome_pkg}, \code{ensdb_pkg},
#'   and \code{genome_name}. When \code{NULL} (default), the built-in
#'   configurations are used (see \code{\link{get_available_genomes}}).
#' @param edb Optional \code{EnsDb} object. Use this for any build whose
#'   annotation is not an installable package, including mm39: get one
#'   from AnnotationHub (\code{AnnotationHub::query(ah, c("EnsDb",
#'   "Mus musculus"))}) or build one from a GTF with
#'   \code{ensembldb::ensDbFromGtf()} and \code{ensembldb::EnsDb()}.
#'   Must be on the same build as \code{genome}. Overrides the
#'   configuration's \code{ensdb_pkg}.
#' @param genome Optional \code{BSgenome} object. Overrides the
#'   configuration's \code{bsgenome_pkg}.
#'
#' @return A list with components:
#' \describe{
#'   \item{input_protein_id}{Original protein ID supplied.}
#'   \item{ensembl_protein_id}{Resolved Ensembl protein ID.}
#'   \item{phosphosite}{Amino acid position.}
#'   \item{peptide_sequence}{Input peptide (or \code{NULL}).}
#'   \item{reference_peptide}{Translated peptide from genomic sequence.}
#'   \item{peptide_match}{Logical indicating whether input and reference
#'     peptides match.}
#'   \item{genomic_coordinates}{GRanges of the full peptide region.}
#'   \item{phosphosite_codon_coordinates}{GRanges of the phosphosite codon.}
#'   \item{codon_sequence}{DNA codon sequence.}
#'   \item{translated_sequence}{Translated amino acid(s).}
#'   \item{genome_version}{Genome assembly used.}
#'   \item{annotation_version}{EnsDb package used.}
#' }
#' Returns \code{NULL} if the mapping fails at any step.
#'
#' @details
#' The function proceeds through these steps:
#' 1. Resolve UniProt to Ensembl protein ID (if \code{use_uniprot = TRUE}).
#' 2. Retrieve CDS coordinates from the annotation database.
#' 3. Map amino acid range to genomic coordinates via
#'    \code{ensembldb::proteinToGenome()}.
#' 4. Extract and translate the DNA sequence.
#' 5. Optionally compare with the supplied peptide.
#'
#' @examples
#' \dontrun{
#' # Map a mouse phosphosite (UniProt ID)
#' result <- mapProteinToGenomic("Q9WV60", 15, genome_version = "mm10")
#'
#' # With peptide validation
#' result <- mapProteinToGenomic(
#'   "Q9WV60", 15,
#'   peptide_sequence = "HRSRSRSPDIQAK",
#'   genome_version = "mm10"
#' )
#'
#' # mm39 with an EnsDb from AnnotationHub (Ensembl 109+ is GRCm39)
#' ah <- AnnotationHub::AnnotationHub()
#' edb <- ah[[names(AnnotationHub::query(ah, c("EnsDb", "Mus musculus", "109")))[1]]]
#' result <- mapProteinToGenomic("Q9WV60", 15, genome_version = "mm39", edb = edb)
#'
#' # Using an Ensembl protein ID directly
#' result <- mapProteinToGenomic(
#'   "ENSMUSP00000025207", 15,
#'   use_uniprot = FALSE,
#'   genome_version = "mm10"
#' )
#' }
#'
#' @importFrom GenomicRanges GRanges
#' @importFrom IRanges IRanges
#' @importFrom Biostrings DNAString translate getSeq
#' @importFrom ensembldb cdsBy proteinToGenome proteins
#' @importFrom methods is
#' @export
mapProteinToGenomic <- function(protein_id,
                                phosphosite,
                                peptide_sequence = NULL,
                                use_uniprot = TRUE,
                                genome_version = "mm10",
                                genome_configs = NULL,
                                edb = NULL,
                                genome = NULL) {


  # Default genome configurations
  if (is.null(genome_configs)) {
    genome_configs <- .default_genome_configs()
  }

  # Validate genome version
  if (!genome_version %in% names(genome_configs)) {
    stop("Unsupported genome version: '", genome_version,
         "'. Available: ", paste(names(genome_configs), collapse = ", "))
  }

  config <- genome_configs[[genome_version]]

  # Resolve genome and annotation objects (supplied objects win)
  if (is.null(genome)) {
    genome <- .load_pkg_object(config$bsgenome_pkg)
  }
  annotation_label <- if (is.null(edb)) config$ensdb_pkg else "user-supplied EnsDb"
  if (is.null(edb)) {
    if (is.null(config$ensdb_pkg) || is.na(config$ensdb_pkg)) {
      stop("No installable EnsDb package for '", genome_version, "'. ",
           "Pass edb = an EnsDb on this build (AnnotationHub or ",
           "ensembldb::ensDbFromGtf()); see ?mapProteinToGenomic.")
    }
    edb <- .load_pkg_object(config$ensdb_pkg)
  }

  message("Using genome: ", config$genome_name)
  message("Using annotations: ", annotation_label)

  # Step 1: Resolve UniProt to Ensembl protein ID if needed
  if (use_uniprot) {
    prot_info <- ensembldb::proteins(edb, filter = AnnotationFilter::UniprotFilter(protein_id))
    if (nrow(prot_info) == 0) {
      message("UniProt ID not found in annotation database: ", protein_id)
      return(NULL)
    }
    protein_id_resolved <- prot_info$protein_id[1]
  } else {
    protein_id_resolved <- protein_id
  }

  message("Fetching CDS for protein: ", protein_id_resolved)
  cds_grl <- ensembldb::cdsBy(
    edb, by = "tx",
    filter = AnnotationFilter::ProteinIdFilter(protein_id_resolved)
  )
  if (length(cds_grl) == 0) {
    message("No CDS found for: ", protein_id_resolved)
    return(NULL)
  }
  message("  ", length(cds_grl), " transcript(s) found")

  # Step 2: Validate protein sequence length
  prot_seq <- ensembldb::proteins(
    edb, filter = AnnotationFilter::ProteinIdFilter(protein_id_resolved)
  )$protein_sequence
  if (nchar(prot_seq) < phosphosite) {
    message("Phosphosite position (", phosphosite,
            ") exceeds protein length (", nchar(prot_seq), ")")
    return(NULL)
  }

  # Step 3: Determine AA range from peptide or phosphosite
  if (!is.null(peptide_sequence)) {
    pep_len <- nchar(peptide_sequence)
    center_offset <- floor(pep_len / 2)
    aa_start <- phosphosite - center_offset
    aa_end <- phosphosite + (pep_len - center_offset - 1)
  } else {
    aa_start <- phosphosite
    aa_end <- phosphosite
  }

  aa_range <- IRanges::IRanges(start = aa_start, end = aa_end)
  names(aa_range) <- protein_id_resolved

  # Step 4: Map AA -> genome (entire peptide)
  gr <- tryCatch({
    ensembldb::proteinToGenome(aa_range, edb)[[1]]
  }, error = function(e) {
    message("Mapping failed: ", e$message)
    return(NULL)
  })
  if (is.null(gr) || length(gr) == 0) {
    message("No genomic mapping result.")
    return(NULL)
  }

  # Step 5: Map AA -> genome (just central phosphosite codon)
  center_range <- IRanges::IRanges(start = phosphosite, end = phosphosite)
  names(center_range) <- protein_id_resolved
  center_gr <- tryCatch({
    ensembldb::proteinToGenome(center_range, edb)[[1]]
  }, error = function(e) {
    message("Failed to extract center codon: ", e$message)
    return(NULL)
  })

  # Step 6: Harmonize chromosome naming with the genome (Ensembl "1" -> UCSC "chr1")
  gr <- .match_seqlevels_style(gr, genome)
  if (!is.null(center_gr)) center_gr <- .match_seqlevels_style(center_gr, genome)

  # Step 7: Extract DNA sequence and translate
  dna_seq <- Biostrings::getSeq(genome, gr)
  codon_seq <- paste(as.character(dna_seq), collapse = "")
  translated_aa <- as.character(Biostrings::translate(Biostrings::DNAString(codon_seq)))

  # Step 8: Match peptide
  ref_peptide <- NULL
  peptide_match <- NA
  if (!is.null(peptide_sequence)) {
    ref_peptide <- translated_aa
    peptide_match <- identical(peptide_sequence, ref_peptide)
  }

  # Step 9: Return results
  list(
    input_protein_id = protein_id,
    ensembl_protein_id = protein_id_resolved,
    phosphosite = phosphosite,
    peptide_sequence = peptide_sequence,
    reference_peptide = ref_peptide,
    peptide_match = peptide_match,
    genomic_coordinates = gr,
    phosphosite_codon_coordinates = center_gr,
    codon_sequence = codon_seq,
    translated_sequence = translated_aa,
    genome_version = config$genome_name,
    annotation_version = annotation_label
  )
}


#' List available genome configurations
#'
#' Prints the genome assemblies supported by
#' \code{\link{mapProteinToGenomic}} and checks whether the required
#' Bioconductor packages are installed.
#'
#' @param genome_configs Optional named list of custom genome
#'   configurations. When \code{NULL} (default), the built-in
#'   configurations are shown.
#'
#' @return Invisibly returns the configuration list.
#'
#' @examples
#' get_available_genomes()
#'
#' @export
get_available_genomes <- function(genome_configs = NULL) {
  if (is.null(genome_configs)) {
    genome_configs <- .default_genome_configs()
  }

  cat("Available genome versions:\n")
  for (version in names(genome_configs)) {
    config <- genome_configs[[version]]
    desc <- config$description %||% paste(config$bsgenome_pkg, "+", config$ensdb_pkg)
    cat("  ", version, ": ", desc, "\n")

    bsg_installed <- requireNamespace(config$bsgenome_pkg, quietly = TRUE)
    ensdb_needs_edb <- is.null(config$ensdb_pkg) || is.na(config$ensdb_pkg)
    ensdb_installed <- ensdb_needs_edb ||
      requireNamespace(config$ensdb_pkg, quietly = TRUE)

    if (!bsg_installed) {
      cat("    [MISSING] ", config$bsgenome_pkg, "\n")
      cat("    Install: BiocManager::install('", config$bsgenome_pkg, "')\n", sep = "")
    }
    if (!ensdb_installed) {
      cat("    [MISSING] ", config$ensdb_pkg, "\n")
      cat("    Install: BiocManager::install('", config$ensdb_pkg, "')\n", sep = "")
    }
    if (ensdb_needs_edb) {
      cat("    [NOTE] pass edb = an EnsDb object for this build\n")
    }
    if (bsg_installed && ensdb_installed) {
      cat("    [OK] All packages installed\n")
    }
    cat("\n")
  }

  invisible(genome_configs)
}


# Internal: default genome configurations
.default_genome_configs <- function() {
  list(
    "mm10" = list(
      bsgenome_pkg = "BSgenome.Mmusculus.UCSC.mm10",
      ensdb_pkg = "EnsDb.Mmusculus.v79",
      genome_name = "mm10",
      description = "Mouse genome mm10/GRCm38 with Ensembl v79 annotations"
    ),
    "mm39" = list(
      bsgenome_pkg = "BSgenome.Mmusculus.UCSC.mm39",
      ensdb_pkg = NA_character_,
      genome_name = "mm39",
      description = paste("Mouse genome mm39/GRCm39; no EnsDb package exists,",
                          "pass edb = (AnnotationHub or ensembldb::ensDbFromGtf)")
    ),
    "hg38" = list(
      bsgenome_pkg = "BSgenome.Hsapiens.UCSC.hg38",
      ensdb_pkg = "EnsDb.Hsapiens.v86",
      genome_name = "hg38",
      description = "Human genome hg38/GRCh38 with Ensembl v86 annotations"
    ),
    "hg19" = list(
      bsgenome_pkg = "BSgenome.Hsapiens.UCSC.hg19",
      ensdb_pkg = "EnsDb.Hsapiens.v75",
      genome_name = "hg19",
      description = "Human genome hg19/GRCh37 with Ensembl v75 annotations"
    )
  )
}



# Internal: load the main object of an annotation/genome package
.load_pkg_object <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required but not installed.\n",
         "Install with: BiocManager::install('", pkg, "')")
  }
  get(pkg, envir = asNamespace(pkg))
}


# Internal: give gr the seqlevels style of genome (e.g. Ensembl -> UCSC)
.match_seqlevels_style <- function(gr, genome) {
  target <- tryCatch(GenomeInfoDb::seqlevelsStyle(genome)[1], error = function(e) NA)
  if (is.na(target)) return(gr)
  tryCatch({
    GenomeInfoDb::seqlevelsStyle(gr) <- target
    gr
  }, error = function(e) {
    if (!all(grepl("^chr", GenomeInfoDb::seqlevels(gr)))) {
      GenomeInfoDb::seqlevels(gr) <- paste0("chr", GenomeInfoDb::seqlevels(gr))
    }
    gr
  })
}
