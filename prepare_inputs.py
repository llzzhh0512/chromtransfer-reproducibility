#!/usr/bin/env python
"""Build the filtered inputs used by the figure notebooks.

Reads the recomputed 124-feature table and the published AUPRC table, drops
the 32 TF pairs listed in removed_pairs.csv, and writes one row per retained
pair and direction. ChromTransfer-Reg scores are replaced by
input/reg_metrics.tsv (or reg/metrics.tsv) when that retrained table is present.

Input
    removed_pairs.csv
    source/features_425pairs_rerun.csv
    source/dict_Supplementary_Table_S3.xlsx
    source/raw_Supplementary_Table_S2_AUPRC_AUROC.csv
    source/raw_Supplementary_Table_SX_y_true_mean.csv
    source/Table_peakNumberOver1k_TFHMCA.xlsx
    source/TF_h5Column_mask_dict_newVersionFiltered.json
    source/GR2022_AUPRC_TableS3.xlsx
    input/reg_metrics.tsv  (optional; preferred)
    reg/metrics.tsv        (optional fallback)
Output
    input/
"""

from __future__ import annotations

import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "notebooks") not in sys.path:
    sys.path.insert(0, str(ROOT / "notebooks"))

from paths import INPUT, REDO, REG, SOURCE

OUT = INPUT
CHROMATIN = {
    "ATAC-seq", "DNase-seq", "FAIRE-seq", "H2AZ", "H2Bub", "H3K27ac", "H3K27me3",
    "H3K36me3", "H3K4me1", "H3K4me2", "H3K4me3", "H3K56ac", "H3K79me2",
    "H3K9K14ac", "H3K9ac", "H3K9me2", "H3K9me3", "H3ac", "H4K16ac",
    "H4K20me1", "H4K20me3", "H4K5ac",
}
MODEL_NAME = {
    "SeqOnly": "ChromTransfer-Base",
    "Seq+Cons": "ChromTransfer-Cons",
    "Seq+Cons+Reg": "ChromTransfer-Reg",
}


def normalize_pair(human_id, mouse_id):
    pair = "h{}_m{}".format(human_id, mouse_id)
    return re.sub(r"(?<=\d)_(\d+)(?=_m|$)", r"r\1", pair)


def prevalence_cell(cell):
    """Match y_true keys, which rewrite a trailing _1/_2 replicate as r1/r2."""
    return cell.replace("_1", "r1").replace("_2", "r2")


def load_removed():
    removed = pd.read_csv(REDO / "removed_pairs.csv")
    tf = removed[~removed.factor.isin(CHROMATIN)].copy()
    chromatin = removed[removed.factor.isin(CHROMATIN)].copy()
    tf["cell"] = [normalize_pair(h, m) for h, m in zip(tf.human_id, tf.mouse_id)]
    chromatin["cell"] = [normalize_pair(h, m) for h, m in zip(chromatin.human_id, chromatin.mouse_id)]
    return tf, chromatin


def feature_name_map():
    schema = pd.read_excel(SOURCE / "dict_Supplementary_Table_S3.xlsx", sheet_name="Sheet3")
    schema = schema.dropna(subset=["original_name"])
    schema = schema[~schema.original_name.astype(str).str.startswith("AUPRC of ")]
    mapping = {}
    for row in schema.itertuples(index=False):
        full = row.full_name if isinstance(row.full_name, str) and row.full_name.strip() else row.original_name
        mapping[row.original_name] = full
    return mapping


def reg_metrics_path() -> Path | None:
    for path in (INPUT / "reg_metrics.tsv", REG / "metrics.tsv"):
        if path.is_file():
            return path
    return None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    tf_removed, chromatin_removed = load_removed()
    drop_cells = set(tf_removed.cell)

    features = pd.read_csv(SOURCE / "features_425pairs_rerun.csv")
    kept_features = features[~features.Cell_Type.isin(drop_cells)].copy()
    if kept_features.Cell_Type.nunique() != 393:
        raise SystemExit("expected 393 pairs, got {}".format(kept_features.Cell_Type.nunique()))
    names = feature_name_map()
    missing = [c for c in kept_features.columns if c not in ("TF", "Cell_Type", "Species") and c not in names]
    if missing:
        raise SystemExit("features without display names: {}".format(missing[:8]))
    kept_features.to_csv(OUT / "features_393pairs.csv", index=False)

    auprc = pd.read_csv(SOURCE / "raw_Supplementary_Table_S2_AUPRC_AUROC.csv")
    parsed = auprc.Dataset.str.split("|", n=1, expand=True)
    auprc["TF"] = parsed[0].str.strip()
    auprc["cell"] = parsed[1].str.strip()
    auprc_kept = auprc[~auprc.cell.isin(drop_cells)].copy()
    if len(auprc_kept) != 393:
        raise SystemExit("AUPRC retained rows {} != 393".format(len(auprc_kept)))
    if set(auprc_kept.cell) != set(kept_features.Cell_Type):
        raise SystemExit("AUPRC cells do not match feature cells")
    auprc_kept.drop(columns=["cell"]).to_csv(OUT / "auprc_393pairs.csv", index=False)

    ytrue = pd.read_csv(SOURCE / "raw_Supplementary_Table_SX_y_true_mean.csv")
    ytrue = ytrue.rename(columns={"Unnamed: 0": "key"})
    parts = ytrue.key.str.split(", ", n=3, expand=True)
    ytrue["TF"] = parts[0]
    ytrue["cell"] = [normalize_pair(h, m) for h, m in zip(parts[1], parts[2])]
    ytrue["cell"] = ytrue["cell"].map(prevalence_cell)
    ytrue["trained_on"] = parts[3].str.replace("trained on ", "", regex=False)
    auprc_kept["prevalence_cell"] = auprc_kept["cell"].map(prevalence_cell)
    ytrue_kept = ytrue[ytrue.cell.isin(set(auprc_kept.prevalence_cell))].copy()
    if len(ytrue_kept) != 786:
        raise SystemExit("y_true retained rows {} != 786".format(len(ytrue_kept)))
    ytrue_kept.to_csv(OUT / "y_true_mean_393pairs.csv", index=False)

    feature_cols = [c for c in kept_features.columns if c not in ("TF", "Cell_Type", "Species")]
    rows = []
    auprc_by_cell = auprc_kept.set_index("cell")
    y_by_key = ytrue_kept.set_index(["cell", "trained_on"])["y_true_mean"]
    prevalence_of = auprc_kept.set_index("cell")["prevalence_cell"]
    for species, trained_on in (("hg38", "Human"), ("mm10", "Mouse")):
        block = kept_features[kept_features.Species == species].set_index("Cell_Type")
        for cell, feat in block.iterrows():
            src = auprc_by_cell.loc[cell]
            train_genome = "hg38" if trained_on == "Human" else "mm10"
            test_genome = "mm10" if trained_on == "Human" else "hg38"
            record = {
                "TF": feat["TF"],
                "cell": cell,
                "human_id": cell.split("_m")[0][1:],
                "mouse_id": cell.split("_m")[1],
                "trained_on": trained_on,
                "tested_on": "Mouse" if trained_on == "Human" else "Human",
                "species": species,
            }
            for col in feature_cols:
                record[names[col]] = feat[col]
            p = float(y_by_key.loc[(prevalence_of.loc[cell], trained_on)])
            record["y_true_mean"] = p
            for short, model in MODEL_NAME.items():
                raw = float(src["AUPRC, {}, Trained on {}, Tested on {}".format(short, train_genome, test_genome)])
                record["AUPRC of {}".format(short)] = raw
                record["AUPRC, {}, Trained on {}, Tested on {}".format(model, trained_on.lower(), record["tested_on"].lower())] = raw
                record["normalized AUPRC of {}".format(short)] = (raw - p) / (1 - p)
                auroc_col = "AUROC, {}, Trained on {}, Tested on {}".format(short, train_genome, test_genome)
                record["AUROC, {}, Trained on {}, Tested on {}".format(model, trained_on.lower(), record["tested_on"].lower())] = float(src[auroc_col])
            rows.append(record)
    analysis = pd.DataFrame(rows)
    if len(analysis) != 786:
        raise SystemExit("analysis rows {}".format(len(analysis)))

    metrics_path = reg_metrics_path()
    if metrics_path is not None:
        cross = pd.read_csv(metrics_path, sep="\t")
        cross = cross[cross.setting == "cross"].copy()
        cross["trained_on"] = cross.train_genome.map({"hg38": "Human", "mm10": "Mouse"})
        cross["tested_on"] = cross.test_genome.map({"hg38": "Human", "mm10": "Mouse"})
        analysis["pair_key"] = analysis.TF + "_" + analysis.cell
        joined = analysis.merge(
            cross[["pair", "trained_on", "tested_on", "auprc", "auroc"]],
            left_on=["pair_key", "trained_on", "tested_on"],
            right_on=["pair", "trained_on", "tested_on"],
            how="left",
            validate="one_to_one",
        )
        if joined.auprc.isna().any():
            raise SystemExit("retrained Reg scores do not cover every analysis row")
        analysis["AUPRC of Seq+Cons+Reg"] = joined.auprc.to_numpy()
        analysis["normalized AUPRC of Seq+Cons+Reg"] = (
            (joined.auprc - analysis.y_true_mean) / (1 - analysis.y_true_mean)
        ).to_numpy()
        for trained_on, tested_on in [("human", "mouse"), ("mouse", "human")]:
            mask = (analysis.trained_on.str.lower() == trained_on) & (analysis.tested_on.str.lower() == tested_on)
            auprc_col = "AUPRC, ChromTransfer-Reg, Trained on {}, Tested on {}".format(trained_on, tested_on)
            auroc_col = "AUROC, ChromTransfer-Reg, Trained on {}, Tested on {}".format(trained_on, tested_on)
            analysis.loc[mask, auprc_col] = analysis.loc[mask, "AUPRC of Seq+Cons+Reg"]
            analysis.loc[mask, auroc_col] = joined.loc[mask, "auroc"].to_numpy()
        analysis = analysis.drop(columns=["pair_key"])
        dest = OUT / "reg_metrics.tsv"
        if metrics_path.resolve() != dest.resolve():
            shutil.copy(metrics_path, dest)
    analysis.to_csv(OUT / "analysis_393pairs.csv", index=False)

    raw = pd.read_excel(SOURCE / "Table_peakNumberOver1k_TFHMCA.xlsx", header=None)
    data = raw.iloc[3:].copy()
    data["human_id"] = data[1].map(lambda x: "" if pd.isna(x) else str(x).strip())
    data["mouse_id"] = data[8].map(lambda x: "" if pd.isna(x) else str(x).strip())
    data["factor"] = data[0].map(lambda x: "" if pd.isna(x) else str(x).strip())
    data["cell"] = [normalize_pair(h, m) if h and m else "" for h, m in zip(data.human_id, data.mouse_id)]
    drop_idx = set(data.index[data.cell.isin(drop_cells | set(chromatin_removed.cell))])
    positions = {idx: i for i, idx in enumerate(data.index)}
    drop_pos = {positions[i] for i in drop_idx}
    keep_pos = [i for i in range(len(data)) if i not in drop_pos]
    chromatin_pos = {
        positions[i]
        for i in data.index[data.factor.isin(CHROMATIN)]
        if i not in drop_idx
    }
    mask = json.loads((SOURCE / "TF_h5Column_mask_dict_newVersionFiltered.json").read_text())
    partner_rows = []
    for tf_name, flags in mask.items():
        flags = np.asarray(flags, dtype=bool)
        if len(flags) != len(data):
            raise SystemExit("mask length {} != {}".format(len(flags), len(data)))
        kept_flags = flags[keep_pos]
        n_chromatin = sum(flags[i] for i in chromatin_pos)
        partner_rows.append({
            "TF": tf_name,
            "partner_columns": int(kept_flags.sum() - n_chromatin),
            "columns_on": int(kept_flags.sum()),
            "chromatin_columns_on": int(n_chromatin),
        })
    partners = pd.DataFrame(partner_rows)
    partners = partners[partners.TF.isin(set(kept_features.TF))].sort_values("TF")
    partners.to_csv(OUT / "partner_counts_393.csv", index=False)

    shutil.copy(SOURCE / "GR2022_AUPRC_TableS3.xlsx", OUT / "GR2022_AUPRC_TableS3.xlsx")
    names_df = pd.DataFrame({"original_name": list(names), "full_name": list(names.values())})
    names_df.to_csv(OUT / "feature_names.csv", index=False)
    print("features", kept_features.shape)
    print("auprc", auprc_kept.shape)
    print("analysis", analysis.shape, "TFs", analysis.TF.nunique())
    print("partners", partners.shape, "median", partners.partner_columns.median())
    print("chromatin columns kept", len(chromatin_pos), "columns dropped", len(drop_pos))
    if metrics_path is not None:
        print("Reg metrics from", metrics_path)


if __name__ == "__main__":
    main()
