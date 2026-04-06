# phosphositeMapper

R package for mapping protein phosphorylation sites to genomic coordinates and analyzing how alternative transcript isoforms affect phosphosite kinase recognition motifs.

## Overview

`phosphositeMapper` provides tools to:

1. **Map phosphosites to genomic coordinates** - Convert protein amino acid positions (from mass spectrometry) to precise genomic coordinates (chromosome, start, end, strand)
2. **Validate mappings** - Confirm that genomic coordinates translate back to the expected protein sequence
3. **Classify kinase motifs** - Identify which kinase family (CDK, CK2, PKA, CK1, etc.) recognizes each phosphosite based on the 13-mer flanking motif
4. **Score kinase specificity** - Quantitative PWM-based scoring against multiple kinase families
5. **Analyze isoform dependence** - Determine how phosphosite motifs change across different transcript isoforms, identifying kinase switches
6. **Cross-species mapping** - Map phosphosites between mouse and human via orthologous protein alignment

## Installation

```r
# Install from GitHub (private repo)
devtools::install_github("jpurzner/phosphositeMapper")

# Install Bioconductor dependencies first if needed
BiocManager::install(c("GenomicRanges", "Biostrings", "BSgenome",
                        "GenomicFeatures", "BSgenome.Mmusculus.UCSC.mm39"))
```

## Quick Start

### Map a phosphosite to genomic coordinates

```r
library(phosphositeMapper)

# Map mouse protein Q9QYR6 (Map1a), phosphosite at S1634
result <- mapProteinToGenomic(
  protein_id = "Q9QYR6",
  phosphosite = 1634,
  peptide_sequence = "QGWRETSPTRGEP",
  genome_version = "mm39"
)

# Returns genomic coordinates (GRanges) + validation info
result$genomic_coordinates
result$peptide_match
```

### Classify kinase motifs

```r
# Classify a 13-mer motif centered on the phosphosite
classify_kinase_motif("QGWRETSPTRGEP")
# [1] "CDK (S/T-P)"

classify_kinase_family("CDK (S/T-P)")
# [1] "Proline-directed (CDK/MAPK)"

# Get quantitative scores against all kinase families
score_kinase_motifs("QGWRETSPTRGEP")
#   kinase score
# 1    CDK   4.0
# 2    CK2   0.0
# 3    PKA   1.0
# ...
```

### Validate mapping via sequence alignment

```r
library(BSgenome.Mmusculus.UCSC.mm39)

# Validate that genomic coordinates translate to expected peptide
validation <- validate_phosphosite_coordinates(
  granges = result$genomic_coordinates,
  expected_peptide = "QGWRETSPTRGEP",
  genome = "mm39"
)
validation$valid
validation$match_type
validation$percent_identity
```

### Map phosphosite via UniProt/EBI API

```r
# Query EBI for genomic coordinates of a UniProt protein
coords <- query_ebi_coordinates("Q9QYR6")
coords$chromosome
coords$exons

# Map specific position to genome
genomic <- map_protein_pos_to_genome(
  protein_pos = 1634,
  ebi_coords = coords
)
```

### Cross-species ortholog alignment

```r
# Align mouse and human orthologs, map residue positions
alignment <- map_ortholog_residues(
  mouse_seq = fetch_uniprot_fasta("Q9QYR6"),  # mouse Map1a
  human_seq = fetch_uniprot_fasta("P78559")   # human MAP1A
)
alignment$pct_identity
# Look up mouse position 1634 in human
alignment$residue_map[alignment$residue_map$mouse_pos == 1634, ]
```

## Core Functions

| Function | Module | Description |
|----------|--------|-------------|
| `mapProteinToGenomic()` | mapping | Map protein position to genomic coordinates via EnsDb |
| `validate_phosphosite_coordinates()` | validation | Validate genomic coordinates by back-translation |
| `extract_and_translate()` | validation | Extract DNA from GRanges and translate to protein |
| `classify_kinase_motif()` | kinase | Classify 13-mer motif by kinase consensus |
| `classify_kinase_family()` | kinase | Group motif classes into kinase families |
| `score_kinase_motifs()` | kinase | Quantitative PWM scores against 8 kinase families |
| `resolve_uniprot_accession()` | uniprot | Resolve/update UniProt accessions via REST API |
| `fetch_uniprot_fasta()` | uniprot | Fetch protein sequence from UniProt |
| `find_peptide_in_sequence()` | uniprot | Locate peptide within full protein sequence |
| `query_ebi_coordinates()` | uniprot | Get genomic coordinates from EBI Proteins API |
| `map_protein_pos_to_genome()` | uniprot | Convert protein position to genomic using EBI exon data |
| `map_ortholog_residues()` | orthologs | Align orthologous proteins and map residue positions |

## Supported Genomes

- Mouse: mm10 (GRCm38), mm39 (GRCm39)
- Human: hg38 (GRCh38)

Additional genomes can be used by installing the appropriate BSgenome and EnsDb packages.

## Dependencies

**Required (Bioconductor):**
- GenomicRanges, IRanges, Biostrings, BSgenome, GenomicFeatures

**Required (CRAN):**
- httr, jsonlite

**Optional:**
- BSgenome.Mmusculus.UCSC.mm39 (or other genome packages)
- EnsDb.Mmusculus.v79 (or other annotation packages)
- biomaRt (for ortholog queries)
- pwalign (for protein alignment)

## Citation

If you use this package, please cite:

> Purzner et al. (2026). Splicing and alternative TSS regulation of the phosphoproteome in medulloblastoma. *In preparation.*

## License

MIT
