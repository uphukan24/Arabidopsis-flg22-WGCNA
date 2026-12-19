# Transcriptional and cis-regulatory analysis of flg22-triggered immunity in Arabidopsis

This repository contains the R and shell scripts used to analyze the temporal
transcriptional response to flg22 in *Arabidopsis thaliana*. The analysis is based
on the publicly available RNA-seq dataset
[GSE78735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78735) from
Hillmer et al. (2017), including Col-0, `ein2-1` and `fls2` at 0, 1, 2, 3,
5, 9 and 18 h after flg22 treatment.

The workflow includes weighted gene co-expression network analysis (WGCNA),
module expression and temporal-response analysis, Gene Ontology (GO) enrichment,
transcription factor (TF) family enrichment, hub-gene identification, promoter
cis-motif enrichment and motif-containing gene identification. It also includes
scripts for the associated figures.

## 1. Repository contents

All scripts are stored in the same directory. Number prefixes identify scripts
within each language; they do not imply that all files must be executed in
strict numerical order.

```text
.
├── README.md
├── 01_WGCNA_network_construction.R
├── 02_module_expression_trajectories.R
├── 03_GO_enrichment.R
├── 04_hub_gene_network.R
├── 05_gene_set_overlap_enrichment.R
├── 06_prepare_HOMER_BED_files.R
├── 07_motif_dotplot.R
├── 08_gene_expression_heatmaps.R
├── 09_WT_peak_time_and_AUC_dependency.R
├── 10_motif_target_defense_donut.R
├── 00_setup_homer.sh
├── 01_prepare_homer_inputs.sh
├── 02_run_homer_enrichment.sh
├── 03_scan_homer_motifs.sh
└── 04_extract_selected_TF_targets.sh
```

### R scripts

| Script | Description |
| --- | --- |
| `01_WGCNA_network_construction.R` | Expression filtering, signed network construction, module identification and merging, module membership, eigengene heatmap and dendrograms. |
| `02_module_expression_trajectories.R` | Mean expression trajectories for all 15 WGCNA modules. |
| `03_GO_enrichment.R` | Per-module GO enrichment and corresponding dot plots. |
| `04_hub_gene_network.R` | Identification of top hub genes and construction of TOM-based hub-gene subnetworks. |
| `05_gene_set_overlap_enrichment.R` | Shared hypergeometric overlap calculation for TF-family enrichment and overlaps between the up/down-regulated gene sets of `ein2-1` and `fls2`. Also exports TF membership. |
| `06_prepare_HOMER_BED_files.R` | R alternative for creating module-specific and background BED files from existing strand-specific promoter coordinates. |
| `07_motif_dotplot.R` | Known cis-motif enrichment dot plot showing up to ten motifs per TF family per module. |
| `08_gene_expression_heatmaps.R` | Shared expression heatmap routine for hub genes, selected TFs, and PTI/elicitor-associated motif-containing genes. |
| `09_WT_peak_time_and_AUC_dependency.R` | WT peak-time classification, module temporal composition, baseline-corrected AUC and FLS2/EIN2 dependency-score heatmap. |
| `10_motif_target_defense_donut.R` | Donut plots showing categories of unique motif-containing genes. |

### Shell scripts

| Script | Description |
| --- | --- |
| `00_setup_homer.sh` | Optional one-time HOMER installation and compatibility correction. |
| `01_prepare_homer_inputs.sh` | Indexes the reference genome, derives chromosome lengths, extracts strand-specific promoters, and generates module/background BED files. |
| `02_run_homer_enrichment.sh` | Performs known and de novo promoter motif enrichment using HOMER. |
| `03_scan_homer_motifs.sh` | Independently scans promoters for known and de novo motifs and consolidates motif–gene associations. |
| `04_extract_selected_TF_targets.sh` | Selects up to ten known motifs per TF family per module and extracts the corresponding motif-containing genes. |

## 2. Software requirements

- R and RStudio (RStudio is optional; scripts also run using `Rscript`).
- R packages: WGCNA, matrixStats, tidyverse, ggplot2, ggh4x, pheatmap, igraph,
  scales, RColorBrewer, heatmaply, htmlwidgets, clusterProfiler, enrichplot,
  org.At.tair.db, and the Bioconductor dependencies installed by the setup script.
- Bash, Conda/Miniforge, HOMER 5.1, BEDTools, SAMtools and Python 3 (standard library).

The shell workflow was developed for an Apple Silicon MacBook Pro using the
Conda environment `homer_env`.

## 3. Input data

The raw RNA-seq dataset is available through GEO. These scripts start from
preprocessed RPKM expression matrices and existing gene-set/annotation files;
they do not include raw-read processing, read alignment, differential expression
calling, conversion of counts to RPKM, or the generation of all curated tables.

Place the following inputs in a working directory accessible to the scripts.

| Input file | Description |
| --- | --- |
| `RPKM_ef.csv` | RNA-seq expression matrix with gene IDs in the first column and 63 numeric sample profiles. |
| `RPKM_ef_0.3cv_avg_wgcna_1.csv` | Filtered expression table containing gene IDs, 21 averaged expression profiles and WGCNA module assignments (`Gene_ID`, 21 numeric expression columns, `modules`). |
| `Ath_TF_list_edited.csv` | Arabidopsis TF gene IDs and family assignments (first two columns). |
| `up_down_ein.csv` and `up_down_fls.csv` | Gene IDs and up/down-regulated gene-set labels used for the mutant overlap analysis (original columns 1 and 23 for `ein2-1`; 3 and 4 for `fls2`). |
| `<module>_MM_Pvalue.csv` | Module-specific membership tables containing `Gene_ID`, `MM` and `Pvalue`; e.g., `M9_MM_Pvalue.csv`. |
| `TAIR10_chr_all.fa` | Arabidopsis TAIR10 reference genome FASTA. |
| `TAIR10.bed` | Original annotation in BED format, with chromosome, zero-based start, end, gene ID, score and strand in columns 1–6. |
| `motif_dotplot.csv` | Formatted known-motif enrichment table containing `Motif`, `q_value_Benjamini`, `percentage_of_targets`, `Modules` and `family`. |
| `heatmap_hubs.csv` | Curated hub-gene list containing `Gene`, `Anot` and `Module`. |
| `TF_enrichment_heatmap.csv` | Curated TF list containing `Gene`, `Anot` and `Module`. |
| `M8_M9_M13_explicit_PTI_elicitor_targets.csv` | Curated motif-containing PTI/elicitor-associated gene list with `GeneID`, `Anot` and `Module_target`. |
| `M8_M9_M13_circular_plot_input.csv` | Module-level counts of motif-containing gene categories, with `Module`, `Category`, `Gene_Count` and `Total_Genes`. |

The reference FASTA and gene annotation must use the same coordinate assembly
and chromosome identifiers, including organellar chromosomes. The actual
reference sequence lengths are obtained directly from the FASTA index.

The original RPKM table has 63 samples; the downstream averaged expression table
has 21 genotype–time-point profiles. The exact averaging and manual WGCNA
color-to-publication-module mapping used to create that table are not included
in the supplied scripts. The averaged table, module membership and curated
annotation tables must be supplied for the corresponding downstream analyses.

## 4. Analysis parameters

| Analysis | Parameters |
| --- | --- |
| Gene filtering | Mean RPKM > 1 and coefficient of variation > 0.3 |
| WGCNA | Signed adjacency, soft threshold power 12, signed TOM, minimum TOM denominator, average-linkage clustering |
| Dynamic tree cut | deepSplit = 1; minClusterSize = 50; pamRespectsDendro = FALSE |
| Module merging | Eigengene dissimilarity cut height = 0.2 |
| GO enrichment | All ontologies; BH adjustment; p-value cutoff 0.05; q-value cutoff 0.05 |
| Hub genes | Absolute module membership > 0.8; p < 0.05; top 30 hubs; top 15 labeled |
| Hub subnetwork | Recomputed TOM at power 12; adjacency threshold 0.2 |
| TF and DEG overlap tests | One-sided hypergeometric tests; declared universe of 38,312 genes; raw p-values |
| Peak-time classification | Earliest time point with maximum WT expression; 0, 1, 2, 3, 5, 9 or 18 h |
| AUC dependency | log2(RPKM + 1), baseline correction relative to 0 h, nonnegative module-mean response, trapezoidal AUC, dependency = 1 - mutant AUC/WT AUC |
| Promoter intervals | 2,500 bp upstream of the annotated transcription start, strand specific |
| HOMER enrichment modules | M8, M9, M11 and M13 |
| HOMER background population | All WGCNA genes with available promoters |
| HOMER de novo motif lengths | Default 8, 10 and 12 bp |
| HOMER threads | 6, configurable |
| Motif dot plot | M8, M9 and M13; up to 10 motifs per TF family per module, ranked by increasing q-value and then decreasing percentage of target promoters |

Promoters at chromosome boundaries are clipped to the available sequence. For
genes with multiple annotations, the first available promoter in annotation
order is retained. HOMER removes background intervals overlapping target
intervals, so the effective background differs among modules.

## 5. Running the workflow

### Set code and data locations

In Terminal, replace the paths with the locations on your computer. All scripts
are stored in a single code directory, while the input and output files can be
stored in a separate working directory.

```bash
CODE_DIR="/path/to/repository"
WORKDIR="/path/to/analysis_data"
cd "$WORKDIR"
```

In RStudio, set the working directory to the input data directory and open or
source the desired R script. The R scripts use relative paths to input and
output files.

### A. R package installation and HOMER setup (once)

```bash
Rscript "$CODE_DIR/00_install_packages.R"
bash "$CODE_DIR/00_setup_homer.sh"
```

Install [Miniforge](https://conda-forge.org/download/) first if Conda is not
available. The HOMER setup script applies the local HOMER 5.1/Perl compatibility
correction when needed, after backing up the original file. This addresses the
`HomerSVGLogo.pm` report-generation error and does not alter motif discovery.

### B. Network construction, expression analysis and enrichment

```bash
Rscript "$CODE_DIR/01_WGCNA_network_construction.R"
```

Once the 21-profile expression and publication module-assignment table and
relevant gene-set tables are available, run:

```bash
Rscript "$CODE_DIR/02_module_expression_trajectories.R"
Rscript "$CODE_DIR/03_GO_enrichment.R"
Rscript "$CODE_DIR/04_hub_gene_network.R"
Rscript "$CODE_DIR/05_gene_set_overlap_enrichment.R" tf
Rscript "$CODE_DIR/05_gene_set_overlap_enrichment.R" deg
Rscript "$CODE_DIR/09_WT_peak_time_and_AUC_dependency.R"
```

The GO script defaults to M6, M7, M8, M9, M11, M12 and M13. Specific modules may
be provided, for example:

```bash
Rscript "$CODE_DIR/03_GO_enrichment.R" M8 M9 M11 M13
Rscript "$CODE_DIR/04_hub_gene_network.R" M9
```

Without module arguments the hub script processes the available membership
files for the four selected modules. The overlap script accepts `tf`, `deg`
or `both`. The same shared hypergeometric procedure is used for TF-family
enrichment and mutant DEG overlap.

### C. Prepare promoters and perform HOMER motif enrichment

Activate the HOMER environment and run:

```bash
conda activate homer_env
bash "$CODE_DIR/01_prepare_homer_inputs.sh" "$WORKDIR"
bash "$CODE_DIR/02_run_homer_enrichment.sh" "$WORKDIR"
bash "$CODE_DIR/03_scan_homer_motifs.sh" "$WORKDIR"
```

If strand-specific `promoters_2500bp.bed` already exists, the alternative R
script below can be used to generate the BED files instead of the first shell
script. Both methods are not required.

```bash
Rscript "$CODE_DIR/06_prepare_HOMER_BED_files.R"
```

For example, the central HOMER enrichment command for M8 is:

```bash
findMotifsGenome.pl M8_gene.bed TAIR10_chr_all.fa M8_HOMER_output/ \
  -size given -bg Background_genes.bed -p 6
```

The shell enrichment script runs each module sequentially and checks for
expected motif and HTML outputs. It does not overwrite an existing enrichment
directory. Move existing outputs or use a fresh working directory for a rerun.

Known motif scans use `knownResults/known*.motif`; de novo scans use
`homerMotifs.all.motifs`. Both use the supplied full promoter intervals.
A background file is not needed when scanning for individual motif occurrences.

### D. Plot enriched motifs and extract selected known-motif targets

After formatting the known enrichment report into `motif_dotplot.csv`, run:

```bash
Rscript "$CODE_DIR/07_motif_dotplot.R"
MODULES="M8 M9 M13" DOTPLOT=motif_dotplot_top10.csv \
  bash "$CODE_DIR/04_extract_selected_TF_targets.sh" "$WORKDIR"
```

This uses the selected motif list from the dot plot and matches actual known
motif matrix identities rather than de novo rank numbers. To use the original
formatted motif table instead, omit the `DOTPLOT` override.

### E. Gene expression heatmaps and defense-category donut charts

After supplying the curated gene annotation and category-count tables:

```bash
Rscript "$CODE_DIR/08_gene_expression_heatmaps.R"
Rscript "$CODE_DIR/10_motif_target_defense_donut.R"
```

One reusable pheatmap routine is used for all three expression heatmaps
(hub genes, selected TFs and PTI/elicitor-associated motif-containing genes).
The original log2(RPKM + 1) transformation, row clustering, column order,
annotation and visual settings are retained.

### Example: rerun HOMER for an individual module

```bash
MODULES="M9" THREADS=6 bash "$CODE_DIR/02_run_homer_enrichment.sh" "$WORKDIR"
MODULES="M9" THREADS=6 bash "$CODE_DIR/03_scan_homer_motifs.sh" "$WORKDIR"
MODULES="M9" bash "$CODE_DIR/04_extract_selected_TF_targets.sh" "$WORKDIR"
```

Prepare M9 and the background BED file first. Combined output files reflect
the modules in the current run.

## 6. Principal outputs

| Analysis | Main output files |
| --- | --- |
| WGCNA | `RPKM_ef_0.3cv.csv`, `gene_modules_assign.csv`, `module_assignment_with_colors.csv`, `Module_count_merged.csv`, `geneModuleMembership.csv`, `MMPvalue.csv`, `corr_ME_samples.csv`, `networkConstruction-stepByStep_14k.RData`, dendrogram and eigengene PDFs |
| Module expression | `module_expression_trajectories.csv`, `module_expression_trajectories.pdf` |
| GO enrichment | `GO_enrichment_<module>.csv` and PDF dot plots |
| Hub analysis | `<module>_top30_hubs.csv`, `<module>_top15_hubs.csv`, network edge/node tables and PDFs |
| TF-family and DEG overlap | Overlap counts, hypergeometric p-value tables, heatmaps, `TF_membership_by_module.csv` |
| Temporal analysis | `WT_peak_time_classification.csv`, `module_temporal_composition.csv`, `Module_baseline_corrected_trajectories.csv`, `Module_AUC.csv`, `Module_AUC_dependency_scores.csv` and corresponding plots |
| Promoter and BED files | `ara_chr_len_TAIR10.txt`, `promoters_2500bp.bed`, `<module>_gene.bed`, `Background_genes.bed` |
| HOMER enrichment | `<module>_HOMER_output/homerResults.html`, `knownResults.html`, `knownResults.txt`, motif matrices and parameters |
| Motif occurrences | `<module>_known_targets.txt`, `<module>_denovo_targets.txt`, `HOMER_motif_gene_associations.csv` |
| Selected motifs | `motif_dotplot_top10.csv`, `motif_dotplot.pdf`, `selected_known_TF_targets.csv`, `selected_known_TF_match_summary.csv` |
| Expression heatmaps | `hub_gene_expression_heatmap.pdf`, `TF_expression_heatmap.pdf`, `PTI_elicitor_target_expression_heatmap.pdf` |
| Donut charts | `motif_target_defense_donut.pdf` |

The expected promoter counts in the supplied study data were M8: 468; M9: 1,241;
M11: 154; M13: 1,447; and background: 12,339. Annotation version, available
promoters and module assignments may affect counts.

## 7. Interpretation and reproducibility

- WGCNA color-based labels are not assumed to correspond automatically to the
  publication labels M1–M15. The original mapping must be retained alongside
  the averaged expression table.
- The gene-set overlap analysis calculates hypergeometric enrichment, not
  Pearson or Spearman correlations. Duplicate gene/group pairs are removed
  to maintain consistent set sizes. The original 38,312-gene universe and
  raw p-values are retained; confirm the tested universe and appropriateness
  of multiple-testing correction before alternative analyses.
- GO uses the original annotation-based default background universe.
- Hub subnetworks use a TOM recomputed on selected hub expression profiles
  following the original call, rather than extracting a submatrix of the
  full signed TOM. Only numeric expression columns are used.
- Mean module trajectories are log2(RPKM + 1), not z-score standardized.
  AUC dependency is a descriptive response-retention metric rather than a
  genotype-by-time significance test or estimate of uncertainty.
- The numeric ranks of HOMER known and de novo motifs are independent.
  The analysis matches known motifs by actual matrix identity, not by an
  unrelated de novo rank. Motif-containing genes are predicted candidates,
  not evidence of direct transcription factor binding or regulation.
- Package installation, repeated analyses and export code have been
  consolidated for reproducibility. The shell BED-generation and
  motif-association scripts use embedded Python to implement the same
  gene-ID filtering and motif-association logic.

Record the software versions and exact reference/annotation and known motif
database used. The R setup produces an R session/version record; the HOMER
environment may be recorded using:

```bash
conda activate homer_env
conda list --explicit > homer_environment_explicit.txt
```

### Validation status

The consolidated R scripts have been statically reviewed; an R runtime and
the complete original input datasets were not available for a full R execution
in the preparation environment. Shell syntax was checked and a simulated
workflow tested, but HOMER was not rerun end-to-end on the full biological
dataset with the consolidated scripts. Verify outputs against the manuscript
in the original analysis environment.

## 8. Data and software resources

- RNA-seq dataset: [NCBI GEO GSE78735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78735).
- [WGCNA](https://cran.r-project.org/package=WGCNA).
- [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/).
- [HOMER](https://homer.ucsd.edu/homer/) and [motif enrichment and scanning documentation](https://homer.ucsd.edu/homer/ngs/peakMotifs.html).
- [BEDTools](https://bedtools.readthedocs.io/).
- [SAMtools](https://www.htslib.org/).
