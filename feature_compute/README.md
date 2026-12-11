# Feature computation notebooks (make16, streamlined)

These notebooks document the original ChromTransfer feature pipeline
(`make16_1` … `make16_17`). Helper `.py` / giant `.sh` runners, debug
notebooks, and duplicate KaKs / Cis250 / plot-only files were removed from
this reproducibility package.

## Included notebooks

| Step | Notebook | Feature group |
|------|----------|---------------|
| 1 | `make16_1_TF_features_peakNumber.ipynb` | Peak number |
| 2 | `make16_2_TF_features_motifRatioLength.ipynb` | Motif ratio / length |
| 3 | `make16_3_TF_features_phastCons.ipynb` | PhastCons |
| 4 | `make16_4_TF_features_conservedRegionRatio.ipynb` | Conserved-region ratios |
| 5 | `make16_5_TF_features_repeatsRatio.ipynb` | Repeat ratios |
| 6 | `make16_6_TF_features_peakSummary.ipynb` | Peak summary combinations |
| 7 | `make16_7_TF_features_PPI.ipynb` | TF–TF interaction |
| 8 | `make16_8_TF_features_PSPiresScore.ipynb` | PSPire |
| 9 | `make16_9_TF_features_IDR.ipynb` | IDR composition |
| 10 | `make16_10_TF_features_cobindingRatio.ipynb` | Cobinding ratio |
| 11 | `make16_11_3_TF_features_proteinConservation_gr2022.ipynb` | Protein conservation (GR2022 cohort notebook) |
| 12 | `make16_12_TF_features_domainScan.ipynb` | Domain alignment |
| 13 | `make16_13_TF_features_IDRScan.ipynb` | IDR alignment |
| 14 | `make16_14_TF_features_MolPhase.ipynb` | MolPhase |
| 15 | `make16_15_TF_features_PhaSePredScores.ipynb` | PhaSePred / related scores |
| 16 | `make16_16_TF_features_KaKs.ipynb` | Ka/Ks |
| 17 | `make16_17_TF_features_TMalign.ipynb` | TM-align |

## Snapshots used by figures

Precomputed cohort tables used by Figure 2 / 3 live under:

```text
../source/tf_features/*/cistrome700_*.csv
../source/tf_features/*/chrombert{Human,Mouse}_*.csv
```

