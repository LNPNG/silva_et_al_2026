# Long-read transcriptome analysis of rat soma and neuropil

This repository contains the analysis code supporting a long-read RNA-sequencing study of sex-associated transcriptomic differences between soma and neuropil samples from rat tissue. The workflow covers read alignment and quality control, transcript discovery and quantification, differential transcript expression, sex-by-compartment interaction testing, differential transcript usage (DTU), functional enrichment, poly(A)-tail analyses, and transcript-level visualization.

> **Publication status:** manuscript citation, DOI, data accession, author list, and repository license must be added when available.

## Study design

The code describes a balanced 2 × 2 design with three biological replicates per group (12 samples in total):

| Code | Sex | Compartment | Replicates |
|---|---|---|---:|
| `FCN` | Female | Neuropil (`Npl`) | 3 |
| `FCS` | Female | Soma (`Smt`) | 3 |
| `MCN` | Male | Neuropil (`Npl`) | 3 |
| `MCS` | Male | Soma (`Smt`) | 3 |

The primary pairwise comparisons are:

- female neuropil versus female soma;
- male neuropil versus male soma;
- female versus male within neuropil;
- female versus male within soma.

A joint model tests the interaction between sex and cellular compartment.

## Workflow overview

1. Align Oxford Nanopore reads to the *Rattus norvegicus* mRatBN7.2/rn7 reference genome.
2. Retain mapped reads, sort and index BAM files, and perform alignment/coverage quality control.
3. Build annotation lookup tables from Ensembl release 113.
4. Discover and quantify annotated and novel transcripts with `bambu`.
5. Test differential transcript expression with `DESeq2` (including optional `ComBat-seq` batch correction in pairwise analyses).
6. Summarize RNA biotypes, normalized-count composition, genes, isoforms, overlaps, expression ranks, transcript structures, and enrichment results.
7. Test sex × compartment interactions using Wald and likelihood-ratio tests.
8. Test differential isoform usage with `IsoformSwitchAnalyzeR`/`DEXSeq` under strict and lax pre-filtering strategies.
9. Evaluate poly(A)-tail lengths and generate locus-level read-density/isoform tracks.
10. Plot heatmaps and expression profiles for selected interaction and isoform-switch candidates.

## Repository contents

### Pre-processing and quality control

| Script | Purpose | Principal outputs |
|---|---|---|
| `00_Rn7_aln.sh` | Aligns basecalled uBAM reads to mRatBN7.2 with Dorado; retains mapped reads and creates sorted/indexed BAM files. | Per-sample BAM, BAM index, and Dorado log files |
| `01_RCS_aln.sh` | Optional alignment to the RCS/YHR174W spike-in reference; calculates mapped-read counts and read-length summaries. | RCS-aligned BAMs and read-count/read-length tables |
| `00_QC_NanoComp_all.sh` | Compares BAM-level sequencing/alignment metrics across all 12 samples with NanoComp. | NanoComp QC report directory |
| `00_bam_to_bigwig.sh` | Converts aligned BAM files to CPM-normalized bigWig coverage tracks. | One `.bw` file per sample |
| `00_mosdepth_exons.sh` | Calculates exon-level coverage with Mosdepth. | Per-sample Mosdepth coverage files |
| `00_exons_ref.sh` | Generates an exon BED file and orchestrates coverage-profile generation with deepTools. | Exon BED, matrix, and metagene coverage profile |
| `00_gtf_to_table.Rmd` | Parses the Ensembl GTF into gene/transcript annotation lookup tables. | Gene IDs, symbols, coordinates, biotypes, and transcript-name tables |

### Differential expression and transcript characterization

| Script | Purpose |
|---|---|
| `01_Soma_FM_analysis.Rmd` | Female-versus-male analysis within soma, including `bambu` quantification, DESeq2 differential transcript expression, PCA, volcano plots, heatmaps, transcript ranking, structural/3′-UTR analyses, and enrichment. |
| `02_Npl_FM_analysis.Rmd` | Female-versus-male analysis within neuropil using the same analysis framework. |
| `03_Female_analysis.Rmd` | Neuropil-versus-soma analysis in females, plus candidate transcript structure and enrichment analyses. |
| `04_Male_analysis.Rmd` | Neuropil-versus-soma analysis in males, plus candidate transcript structure and enrichment analyses. |
| `05_all_RNA_types_and_genes_isoforms_num.Rmd` | Integrates the four comparisons to summarize RNA biotypes, numbers of genes and isoforms, shared/unique transcripts, expression ranks, novel `BambuTx` transcripts, and related figures. |
| `05_lncRNA_barplots.Rmd` | Produces focused summaries and bar plots for lncRNAs and other RNA classes. |
| `06_venn_and_enrich.Rmd` | Creates overlap/Venn analyses and performs Enrichr-based functional enrichment of comparison-specific and shared transcript sets. |
| `10_Mapped_reads_per_sample.Rmd` | Combines female and male normalized DESeq2 count matrices, reshapes the 12 samples, classifies novel transcripts as `BambuTx`, and calculates the percentage of normalized counts contributed by each RNA biotype per sample and condition. Despite its filename, it operates on normalized transcript counts rather than counting mapped BAM reads directly. |

### Interaction, isoform use, and candidate visualization

| Script | Purpose |
|---|---|
| `06_DESeq2_interaction_model.Rmd` | Fits a `~ sex + compartment + sex:compartment` DESeq2 model; evaluates the interaction with Wald and likelihood-ratio tests and plots selected candidates. |
| `06_isoformswitchanalyzer_analysis.Rmd` | Runs DTU analysis using a stricter selected pre-filter, summarizes significant isoforms, classifies switch directions, and annotates alternative splicing/ORF consequences. |
| `06_isoformswitchanalyzer_analysis_lax.Rmd` | Sensitivity analysis using a more permissive pre-filter and parallel DTU summaries. |
| `07_poliAlength.Rmd` | Merges and subsets BAM files for candidate gene sets, extracts poly(A)-related information, and compares poly(A)-tail length distributions among groups. |
| `08_trackplots.Rmd` | Creates candidate-locus coverage and transcript-structure plots with Trackplot and obtains genomic coordinates from a TxDb. |
| `09_heatmap_wald_test_candidates_from_Deseq2_isoform_switch.Rmd` | Selects candidate genes/isoforms and generates heatmaps and expression-profile plots for Wald-test, interaction, and isoform-switch results. |

## Reference data and required inputs

The analyses use the Ensembl *Rattus norvegicus* mRatBN7.2 reference, release 113. The following files are required but are not included in this code-only repository:

- `Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa`
- `Rattus_norvegicus.mRatBN7.2.113.gtf.gz`
- basecalled Oxford Nanopore `.ubam` files or the derived sorted/indexed BAM files;
- the RCS/YHR174W FASTA file, if spike-in analysis is required;
- a rat transcript database (`TxDb`) SQLite file used by the track-plot notebooks;
- intermediate count, annotation, and result tables generated by preceding notebooks;
- female and male annotated normalized DESeq2 count matrices (`norm_deseq2_count_matrix_annotated.txt`) used by `10_Mapped_reads_per_sample.Rmd`;
- candidate/background gene lists used in selected heatmap and enrichment sections.

Raw and processed sequencing data should be linked here after deposition:

> **Data availability:** `[GEO/SRA/ENA accession to be added]`

## Software requirements

### Command-line tools

- Dorado (the scripts reference version 0.9.6)
- SAMtools
- BEDTools
- gffread
- Mosdepth
- NanoComp
- deepTools (`bamCoverage`, `computeMatrix`, and `plotProfile`)
- Trackplot
- Conda or another environment manager is recommended

### R and Bioconductor packages

Core packages used across the R Markdown notebooks include:

```text
AnnotationDbi, bambu, BSgenome, circlize, ComplexHeatmap,
ComplexUpset, data.table, DESeq2, DEXSeq, dplyr, enrichR,
forcats, GenomicRanges, ggplot2, ggpubr, ggrepel,
ggVennDiagram, Guitar, IsoformSwitchAnalyzeR, org.Rn.eg.db,
purrr, RColorBrewer, readr, RMariaDB, rtracklayer, stringr,
sva, tibble, tidyr, tidyverse, VennDiagram, viridis
```

The DTU workflow additionally refers to `BSgenome.Rnorvegicus.UCSC.rn7` for genome-aware isoform consequence analysis.

Package versions were not recorded in the submitted scripts. For archival reproducibility, we recommend adding either an `renv.lock` file or the output of `sessionInfo()` from the environment used for the final analysis.

## Running the workflow

The scripts document the analysis used for the study; they are not currently a turnkey pipeline. Before execution:

1. Clone the repository.
2. Download the required reference and sequencing files.
3. Replace all machine-specific paths beginning with `/media/administrator/`, `/media/administrador/`, or `/home/administrador/` with paths valid on the target system.
4. Create the required Conda/R environments and install the dependencies listed above.
5. Run the scripts in the numerical order indicated by their filenames.
6. Within each R Markdown notebook, execute chunks from top to bottom unless the section explicitly reloads a saved intermediate object.

`10_Mapped_reads_per_sample.Rmd` is a downstream summary notebook and should be run only after the annotated normalized count matrices have been generated by the female and male neuropil-versus-soma analyses. Its main figure output is `bar_mapped_reads_RNA_types_plot.pdf`.

An example shell invocation is:

```bash
bash 00_Rn7_aln.sh
bash 00_QC_NanoComp_all.sh
bash 00_exons_ref.sh
```

R Markdown notebooks can be rendered with:

```r
rmarkdown::render("00_gtf_to_table.Rmd")
```

The larger analysis notebooks contain exploratory and figure-specific sections. They may be more appropriately run interactively, section by section, after updating the configuration paths.

## Statistical criteria encoded in the scripts

The principal pairwise DESeq2 function uses the following defaults:

- minimum count: 20;
- minimum number of samples meeting the count threshold: 3;
- adjusted *p*-value threshold: 0.05;
- absolute log2 fold-change threshold: 0.6.

The interaction notebook fits a full sex-by-compartment model and evaluates the interaction using both a named Wald coefficient and an LRT comparing the full model against `~ sex + compartment`.

The IsoformSwitchAnalyzeR notebooks compare several pre-filtering schemes before running the selected DTU model. Significant DTU results are subsequently summarized using adjusted *p*-values and changes in isoform fraction (`dIF`); consult the corresponding notebook for the exact strict/lax selection applied to each exported table.

## Important reproducibility notes

The following points should be addressed or documented before creating a release associated with the article:

- **Absolute paths:** all scripts currently contain paths specific to the original workstation or external drives. Centralizing them in a configuration file would substantially improve portability.
- **Intermediate objects:** several notebooks assume that objects or files were created by earlier chunks or notebooks. Run them in order and retain their output directory structure.
- **`10_Mapped_reads_per_sample.Rmd`:** the first chunk calls `fread()` before attaching `data.table`; add `library(data.table)` or use `data.table::fread()` for execution in a clean R session. The notebook also uses `pivot_longer()` and `str_detect()`, so `tidyr` and `stringr` must be attached or namespace-qualified. Its plotted percentages are based on normalized DESeq2 counts, not raw mapped-read counts; consider renaming the notebook and output figure accordingly.
- **`01_RCS_aln.sh`:** the sample vector and Dorado alignment commands are commented out. Define `samples` and uncomment the appropriate input path before use.
- **`06_DESeq2_interaction_model.Rmd`:** `sample_ids` must be defined before metadata construction. Also verify the input-column selection carefully; the original selection contains `2_MCN_aln_3_sort` twice before columns are renamed.
- **`08_trackplots.Rmd`:** the first 12-sample `bam_path` object is immediately overwritten by a one-sample object. Select the intended block before execution. Some sample identifiers in this notebook differ from the `1–3` IDs used elsewhere and should be reconciled or explained.
- **Path spelling:** both `administrator` and `administrador` appear in the scripts; these refer to different literal paths on Linux and should be standardized.
- **External services:** enrichment analysis queries Enrichr and therefore requires an internet connection and records results that may change as databases are updated. Report the database names and access date in the manuscript or release metadata.
- **Software versions and random state:** add `sessionInfo()`, environment lock files, and any random seeds used in figure generation or statistical procedures.
- **Large data files:** BAM, bigWig, reference, and intermediate result files should normally be excluded from Git with `.gitignore` and deposited in an appropriate scientific data repository.


## Authors and contact

Code author indicated in the notebooks: **JPS**.

For questions about the analysis, contact:
```text
[Juan Pablo Silva Rodríguez]
[Laboratorio de Neuroplasticidad y Neurogenética]
[juan.silva.r@ug.uchile.cl]
```
