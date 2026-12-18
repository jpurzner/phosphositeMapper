# Null-coalescing operator (internal)
`%||%` <- function(x, alt) if (is.null(x)) alt else x


# Internal: pairwise alignment functions moved from Biostrings to pwalign
# in Bioconductor 3.19. Use pwalign when installed, else Biostrings.
.pwalign_fun <- function(name) {
  if (requireNamespace("pwalign", quietly = TRUE)) {
    return(getExportedValue("pwalign", name))
  }
  getExportedValue("Biostrings", name)
}
