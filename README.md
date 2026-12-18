# phosphositeMapper

R package for placing protein phosphorylation sites on the genome and on
transcript isoforms, and for asking how alternative isoforms change a site
and its kinase motif.

## Overview

`phosphositeMapper` provides tools to:

1. **Map phosphosites to exact genomic codons.** Protein position to the
   three codon nucleotides, phase-aware, including codons split by an intron.
   Sources: EBI Proteins API (`map_protein_pos_to_genome()`), an EnsDb
   (`mapProteinToGenomic()`), or any GTF/TxDb (`transcript_codon_positions()`).
2. **Rescue sites EBI cannot place.** Search the site's +/-7 aa window in
   annotated translations (GENCODE, Ensembl) and take the codon from the
   matching transcript's CDS (`rescue_by_gencode_window()`). Paralog windows
   that hit more than one locus are flagged, not guessed.
3. **Transcript-level coordinates.** List every isoform whose CDS contains a
   codon, with its CDS offset, residue number in that isoform, exon rank,
   frame and whether the codon is split (`map_codon_to_transcripts()`).
4. **Validate mappings** by back-translating the genomic sequence.
5. **Classify kinase motifs** from the 13-mer centred on the site, and score
   seven kinase families with simple position rules.
6. **Map residues between orthologs** by global protein alignment.

> **Version 0.2.0 fixes a codon-phase bug.** Before 0.2.0,
> `map_protein_pos_to_genome()` placed codons at
> `exon_start + 3 * (pos - exon_protein_start)`, which ignores where the
> reading frame sits at each exon boundary. On 2,118 mouse phosphosites
> placed this way only 48% of codons translated to the expected residue;
> most were 1-2 nt off. Coordinates made with earlier versions through the
> EBI route should be regenerated. See `NEWS.md`.

## Installation

```r
# Bioconductor dependencies
BiocManager::install(c("GenomicRanges", "GenomicFeatures", "GenomeInfoDb",
                       "Biostrings", "ensembldb", "AnnotationDbi", "S4Vectors"))
# Optional: genomes, annotation helpers
BiocManager::install(c("BSgenome.Mmusculus.UCSC.mm39", "txdbmaker",
                       "AnnotationHub", "pwalign"))

remotes::install_github("jpurzner/phosphositeMapper")
```

## Quick start

### 1. EBI route: UniProt accession to codon

```r
library(phosphositeMapper)

coords <- query_ebi_coordinates("A2A7S8")     # GRCm39 for mouse
coords$assembly
m <- map_protein_pos_to_genome(402, coords)
m$codon_nt_pos       # 3 genomic positions, 5'->3' in the transcript
m$codon_split        # TRUE if the codon spans an exon junction
m$sequence_consistent  # FALSE: EBI mapped this accession to a transcript of
                       # another isoform; place the site with
                       # rescue_by_gencode_window() instead

# Work offline from a saved response
coords <- parse_ebi_coordinates("A2A7S8.json")
```

EBI returns coordinates on its current assembly (GRCm39, GRCh38). Lift
the three codon nucleotides one by one if you need another build.

Checked on 2,118 mouse phosphosites (851 proteins): every codon from a
`sequence_consistent` record back-translated to the expected residue
(1,943/1,943), and the codon walk reproduced all 11,861 residue
coordinates EBI annotates for those proteins, including 58 split codons.
Combining the EBI route for consistent records with the window rescue
for the rest placed 2,081 sites, all correct.

### 2. Annotation route: GTF/TxDb, no EBI needed

```r
library(BSgenome.Mmusculus.UCSC.mm39)
txdb <- txdbmaker::makeTxDbFromGFF("gencode.vM38.primary_assembly.annotation.gtf")
cds  <- cds_by_transcript(txdb)                 # CDS per transcript, with phase

# Translations: from the GENCODE FASTA, or built from the genome
tl <- read_translations_fasta("gencode.vM38.pc_translations.fa.gz")
# tl <- translate_cds(cds, BSgenome.Mmusculus.UCSC.mm39)

# Rescue sites by sequence window
sites <- data.frame(uniprot_id = c("A2A7S8", "A2A7S8"),
                    aa_position = c(398, 402), residue = c("S", "S"))
seqs <- fetch_uniprot_sequences(sites$uniprot_id)
res  <- rescue_by_gencode_window(sites, seqs, tl, cds)
table(res$outcome)   # rescued / ambiguous_window / no_match / ...
```

### 3. Which isoforms encode a site, and at which residue?

```r
map_codon_to_transcripts("chr4", res$codon_nt_pos[1], "-", cds,
                         genome = BSgenome.Mmusculus.UCSC.mm39)
#   tx_id  gene_id  cds_nt_start frame residue_pos exon_rank codon_split ...
```

`frame != 0` means the isoform covers the nucleotides but reads them in
another frame, so it does not encode the site.

### EnsDb route

```r
# mm10 has an installable EnsDb package
r <- mapProteinToGenomic("Q9QYR6", 1634, peptide_sequence = "QGWRETSPTRGEP",
                         genome_version = "mm10")

# mm39 and other builds: pass an EnsDb (AnnotationHub, or ensembldb::ensDbFromGtf)
ah  <- AnnotationHub::AnnotationHub()
edb <- ah[[names(AnnotationHub::query(ah, c("EnsDb", "Mus musculus", "109")))[1]]]
r <- mapProteinToGenomic("Q9QYR6", 1634, genome_version = "mm39", edb = edb)
```

### Kinase motifs

```r
classify_kinase_motif("QGWRETSPTRGEP")
# [1] "CDK (S/T-P)"
classify_kinase_family("CDK (S/T-P)")
# [1] "Proline-directed (CDK/MAPK)"
score_kinase_motifs("QGWRETSPTRGEP")   # CDK, CK2, PKA, CK1, GSK3, Aurora, ATM
```

### Validation and orthologs

```r
validation <- validate_phosphosite_coordinates(
  granges = r$genomic_coordinates,
  expected_peptide = "QGWRETSPTRGEP",
  genome = "mm10"
)

aln <- map_ortholog_residues(
  query_seq = fetch_uniprot_fasta("Q9QYR6"),    # mouse Map1a
  subject_seq = fetch_uniprot_fasta("P78559")   # human MAP1A
)
aln$pct_identity
lookup_ortholog_position(aln$residue_map, 1634)
```

## Functions

| Function | Description |
|----------|-------------|
| `codon_genomic_positions()` | Exact codon nucleotides from CDS segments (phase-aware) |
| `residue_range_segments()` | Genomic pieces covered by a run of residues |
| `transcript_codon_positions()` | Codon of a residue in an annotated transcript |
| `map_codon_to_transcripts()` | All isoforms containing a codon, with residue number and frame |
| `cds_by_transcript()` | Per-transcript CDS (with phase) from a TxDb or imported GTF |
| `query_ebi_coordinates()` / `parse_ebi_coordinates()` | EBI Proteins coordinates, live or cached |
| `map_protein_pos_to_genome()` | Protein position to codon/segments from EBI data |
| `ebi_phase_consistent()` | Check an EBI record's exon boundaries against the CDS walk |
| `rescue_by_gencode_window()` | Place sites by searching sequence windows in translations |
| `read_translations_fasta()` / `translate_cds()` | Translations from a FASTA or the genome |
| `mapProteinToGenomic()` | Protein position to genome through an EnsDb |
| `validate_phosphosite_coordinates()` / `extract_and_translate()` | Back-translation checks |
| `resolve_uniprot_accession()` / `fetch_uniprot_fasta()` / `fetch_uniprot_sequences()` | UniProt REST helpers |
| `find_peptide_in_sequence()` | Locate a peptide (exact, then 1 mismatch) in a protein |
| `classify_kinase_motif()` / `classify_kinase_family()` / `score_kinase_motifs()` | Kinase motifs |
| `map_ortholog_residues()` / `lookup_ortholog_position()` | Ortholog residue mapping |

## Genomes

Any build with a `BSgenome` and a GTF, TxDb or EnsDb on the same build.
Built-in EnsDb configurations: mm10 (`EnsDb.Mmusculus.v79`), hg38
(`EnsDb.Hsapiens.v86`), hg19 (`EnsDb.Hsapiens.v75`). For mm39 there is no
EnsDb package: pass `edb =`, or use the GTF/TxDb route.

## Tests

Offline tests cover the codon arithmetic on synthetic transcripts and on
saved EBI responses, checked against the residue coordinates EBI reports
for annotated modifications. Tests that need a BSgenome or the network
are skipped when those are missing.

## Citation

> Purzner et al. (2026). Splicing and alternative TSS regulation of the
> phosphoproteome in medulloblastoma. *In preparation.*

## License

MIT
