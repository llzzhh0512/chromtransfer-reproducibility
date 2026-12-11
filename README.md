# ChromTransfer reproducibility package

Minimal package for regenerating the 393-pair paper figures and documenting
the original 124-feature computation notebooks.

## Layout

```text
chromtransfer-reproducibility/
  paths.py                 # package-root helper (no hard-coded redo path required)
  prepare_inputs.py        # build input/ tables (synced with notebooks/00_prepare_inputs.ipynb)
  removed_pairs.csv        # 32 TF pairs + chromatin columns removed from the 425 set
  notebooks/               # figure notebooks only (no twin .py scripts)
  input/                   # tables consumed by the figure notebooks
    ig/                    # precomputed Integrated Gradients summaries
  source/                  # upstream tables + tf_features snapshot used by prepare / Fig 2–3
  output/spearman_shap/    # cluster_classes.csv for Figure 2A
  feature_compute/make16/  # streamlined original feature notebooks (method documentation)
  figures/                 # PDF outputs (gitignored)
```

## Reproduce figures

From this directory (or from `notebooks/`):

1. Optional rebuild of `input/` from `source/`:

```bash
python prepare_inputs.py
# or open notebooks/00_prepare_inputs.ipynb and run all cells
```

2. Open and run the figure notebooks under `notebooks/`:

| Notebook | Content |
|---|---|
| `Figure1_AUPRC.ipynb` | Figure 1 AUPRC distributions / scatters / heatmaps |
| `Figure2_features.ipynb` | Figure 2 feature–AUPRC association |
| `Figure2A_cluster_colored.ipynb` | Figure 2A with cluster-colored labels |
| `Figure3_xgboost.ipynb` | Figure 3 predictability classifier |
| `Figure4_model_comparison.ipynb` | Figure 4 Cons vs Reg comparisons |
| `within_cross_feature_correlation.ipynb` | within vs cross feature correlation |
| `Figure_FUNCODE_IG.ipynb` | FUNCODE Integrated Gradients summaries |
| `Figure_Reg_group_IG.ipynb` | Reg CA/HM/TF Integrated Gradients summaries |
| `sox2_input_ablation_performance.ipynb` | SOX2 Cons / CA+HM / Reg ablation bars |
| `cluster_umap_table.ipynb` | feature-cluster UMAP export |

Environment variables:

- `CHROMTRANSFER_REPRO` — absolute path to this package root
- `CHROMTRANSFER_FONT_DIR` — folder containing `arial.ttf` (optional)

## How the 393-pair feature table is built

```text
source/features_425pairs_rerun.csv   # recomputed 124 features on 425 pairs
        + removed_pairs.csv
        + input/reg_metrics.tsv      # optional Reg score backfill
        ↓  prepare_inputs.py
input/features_393pairs.csv
input/analysis_393pairs.csv
```

`feature_compute/make16/` keeps the original wangyiman step notebooks that
correspond to the 124 feature groups. Those notebooks still contain absolute
paths from the original project and are included as **method documentation**;
the figure-ready 393-pair table in this package comes from the recomputed
`features_425pairs_rerun.csv` after pair filtering, not from re-running make16
inside this folder.

## What was intentionally left out

- Twin `.py` copies of the figure notebooks
- Supplementary S1 workbooks and the supplementary rebuild script
- make16 debug / old KaKs / Cis250 / plot-only notebooks
- Expanded phastCons / IDR shell command dumps
- Model checkpoints (`reg/runs`, Zenodo tar archives)
- DNA / FUNCODE / cobinding HDF5 matrices
