# Proteomics differential abundance analysis

An R command-line workflow for downstream analysis of protein- or gene-group abundance matrices. It accepts DIA-NN `pg_matrix` or `gg_matrix` exports, wide tab-delimited Spectronaut exports, and other wide abundance tables. Sample metadata and contrast definitions determine how each comparison is fitted.

The workflow includes sample quality control, paired and unpaired differential abundance analysis, volcano plots, and optional GO or pathway enrichment.

## Quick start

Use R 4.2 or later. Install `limma` and `statmod` from an R session.

```r
install.packages(c("BiocManager", "statmod"))
BiocManager::install("limma")
```

Run the bundled synthetic example from the repository root.

```sh
Rscript --vanilla run.R --matrix examples/abundance.tsv --samples examples/samples.tsv --contrasts examples/contrasts.tsv --term-map examples/terms.tsv --min-term-size 3 --out results/demo
```

The example includes paired and unpaired comparisons, missing values, a decoy row and synthetic gene sets. Open `results/demo/summary.tsv` for the counts and `results/demo/contrasts/treatment_vs_control/volcano.pdf` for the paired comparison. Each run needs a new output directory. Use `Rscript --vanilla run.R --help` to see the options.

### Real DIA-NN example

The [real data example](examples/real-dia-nn/) contains 200 measured human protein groups from a DIA-NN abundance export, with six samples arranged in three matched pairs. Run it from the repository root.

```sh
Rscript --vanilla run.R --matrix examples/real-dia-nn/abundance.tsv --samples examples/real-dia-nn/samples.tsv --contrasts examples/real-dia-nn/contrasts.tsv --out results/real-dia-nn
```

## Run your own data

```sh
Rscript --vanilla run.R --matrix data/report.pg_matrix.tsv --samples data/samples.tsv --contrasts data/contrasts.tsv --out results/my_experiment
```

The tables use UTF-8. Use a `.csv` extension for comma-separated files, or tab-separated text for other extensions. Some Spectronaut exports use `.xls` for tab-separated text. Export binary Excel workbooks as TSV or CSV first.

| File | Required columns and contents |
| --- | --- |
| Abundance matrix | One row per feature, one unique feature ID, and a numeric abundance column per sample. The default identifier search order is `Protein.Group`, `PG.ProteinAccessions`, `Genes`, `feature_id`. Override it with `--id-column`. Gene labels are taken from `Genes`, `PG.Genes` or `gene_id`, or set with `--gene-column`. |
| Sample sheet | `sample`, `group`, `matrix_column`, plus `pair` for paired contrasts. Use a distinct sample ID per biological sample and copy `matrix_column` exactly from the export, including any spaces or path prefixes. Rows in this file select the samples to analyze. |
| Contrast table | `contrast`, `numerator`, `denominator`, `design`. Use `paired` or `unpaired`. Positive log2 fold changes indicate higher abundance in the numerator. The optional `min_observed` sets the minimum observations in each group or the minimum complete pairs. A blank value uses complete data for that contrast. |
| Term map, optional | `collection`, `term_id`, `term_name`, `gene_id`. Use the same gene ID namespace as the abundance annotation. Supply a versioned reference for your organism, with one row per gene-to-term relationship. Use separate collection names for GO BP, CC, MF and pathway databases. |

Each group in an unpaired comparison needs at least two biological samples. A paired comparison needs at least two pair IDs shared across its groups, with at most one sample per group for each pair ID. The sample audit records which samples enter the model. Resolve technical replicates before creating the sample sheet.

DIA-NN protein groups and gene groups represent different measurement units. Select the matrix that matches the question and keep its original identifiers. For already normalized DIA-NN abundances, use the default `--normalization none`. `--normalization median-common` performs optional log-scale median centering using features observed in every sample. `--scale log2` accepts an already log2-transformed matrix.

## GO enrichment directly from R packages

Install `GO.db` and the Bioconductor organism annotation package once. For human data use `org.Hs.eg.db`. For *Drosophila melanogaster* use `org.Dm.eg.db`.

```r
BiocManager::install(c("GO.db", "org.Dm.eg.db"))
```

```sh
Rscript --vanilla run.R --matrix data/report.pg_matrix.tsv --samples data/samples.tsv --contrasts data/contrasts.tsv --go-db org.Dm.eg.db --out results/fly_go
```

This option reads GO annotations and term names from the installed packages. The analysis uses gene symbols (`SYMBOL`) by default. For FlyBase gene IDs use `--go-keytype FLYBASE`. For human data labeled with Entrez gene IDs use `--go-db org.Hs.eg.db --go-keytype ENTREZID`. Set `--gene-column` if the gene IDs are in a nonstandard column. Match the species and ID type to the experiment. The package versions are recorded in `sessionInfo.txt`.

GO results use `GO_BP`, `GO_CC` and `GO_MF` collections and include ancestor terms from the organism annotation package. Use `--term-map` for frozen annotations, KEGG or custom collections. You can combine it with `--go-db` by using different collection names in the TSV. The synthetic quick start uses a small term map so it can run with only the core dependencies.

## Methods

- **Filtering and QC**. Blank or nonfinite quantities and Spectronaut `Filtered` values are missing. For linear input, zero and negative quantities are also missing. The workflow preserves missing values. If an accession column is present (`Protein.Group`, `PG.ProteinAccessions`, `accessions` or `--accession-column`), features composed entirely of accessions beginning with `REV__`, `CON__`, `DECOY_` or `cRAP-` are excluded. QC includes detection counts, missing fractions, pairwise correlations with shared-feature counts and PCA on complete variable features.
- **Differential abundance**. The unpaired model compares log2 abundances between groups. The paired model uses within-pair log2 differences to estimate the mean change. It discards incomplete pairs separately for each feature. Both models use `limma` with robust empirical Bayes moderation and an abundance trend.
- **Multiple testing**. The primary call uses Benjamini–Hochberg-adjusted P < 0.05 and absolute log2 fold change ≥ 1 by default. Change these with `--alpha` and `--min-log2fc`. Each contrast has its own BH adjustment. A pooled adjustment across all tested feature–contrast combinations is also reported. The separate raw-P candidate table is exploratory.
- **Optional enrichment**. The workflow uses one-sided hypergeometric tests for all, up and down significant sets. Each contrast uses its tested, annotated genes as the background within each collection. Duplicate gene IDs count once and feature labels containing multiple distinct genes are excluded from the mapping. Terms must have at least `--min-term-size` background genes (default 10). BH adjustment runs per contrast, collection and direction across all tested terms, including terms with zero hits.

## Outputs

| Path in a run | Contents |
| --- | --- |
| `summary.tsv` | Tested features and hit counts per contrast |
| `qc/` | Per-sample metrics, correlations, shared-feature counts and PCA status. PCA scores and the PDF are saved when there are enough variable complete features. |
| `normalized_log2.tsv` | Log2 matrix used by the models |
| `contrasts/<contrast>/` | Sample audit, all-feature table with eligibility reasons, significant and exploratory candidate tables, and volcano plot |
| `contrasts/<contrast>/enrichment*.tsv` | Optional enrichment tests, mapping audit and annotation coverage |
| `sample_sheet.tsv`, `contrast_design.tsv`, `settings.tsv`, `input_checksums.tsv`, `sessionInfo.txt` | Run metadata, file fingerprints and R package versions |

This release starts from quantified matrices. Raw spectrum processing, study-specific IP-MS/TurboID control subtraction and literature overlap belong upstream or in separate study analyses. The synthetic example uses fictional identifiers and annotations. Keep working inputs under `data/` and run outputs under `results/` so Git ignores them.

The documentation follows the example of TraianProt for quantitative inputs, analysis modules and test data. [TraianProt](https://github.com/SamueldelaCamaraFuentes/TraianProt)
