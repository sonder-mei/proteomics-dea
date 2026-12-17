# Real DIA-NN data example

This example uses a subset of quantitative proteomics measurements from a human cell-line experiment. Six samples were selected from a DIA-NN protein group matrix, with three matched pairs of control and treatment samples. Protein groups with valid measurements in at least four of the six samples were sorted by ID, and 200 rows were selected at evenly spaced positions. Abundances, protein group IDs and gene IDs come from the original DIA-NN export. Sample columns use generic labels.

| Input | Contents |
| --- | --- |
| `abundance.tsv` | 200 protein groups with measured abundances across six sample columns |
| `samples.tsv` | Three samples per group, with matched pairs labeled `pair_1` through `pair_3` |
| `contrasts.tsv` | A paired treatment-versus-control comparison that requires at least two complete pairs per protein group |

Run this command from the repository root. Installation instructions for the R dependencies are in the [repository README](../../README.md#quick-start).

```sh
Rscript --vanilla run.R --matrix examples/real-dia-nn/abundance.tsv --samples examples/real-dia-nn/samples.tsv --contrasts examples/real-dia-nn/contrasts.tsv --out results/real-dia-nn
```

Open `results/real-dia-nn/summary.tsv` for the counts and `results/real-dia-nn/contrasts/treatment_vs_control/volcano.pdf` for the plot. In the validation run, 132 protein groups met the filtering criteria and were tested. At the default thresholds, eight were significantly higher in the treatment group and 15 were significantly lower. These counts apply to this example subset and the default settings.
