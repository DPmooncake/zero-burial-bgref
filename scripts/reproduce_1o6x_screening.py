"""Reproduce the 1O6X screening results in Section 3.6 and Fig. 6B,C."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # Use the reference packaged with this checkout.
from bgref import apply_zero_burial

DATA = ROOT / "data" / "stability" / "megascale_1o6x_single_mutants.csv"
MODELS = ("ESM-IF1", "ProteinMPNN", "Pythia")
AA_ORDER = list("ARNDCQEGHILKMFPSTWYV")
K = 50


def load_case():
    df = pd.read_csv(DATA, float_precision="round_trip")
    ids = ["mut_id", "mutation_fasta", "pdb_mutation"]
    if len(df) != 1356 or not df[ids].nunique().eq(1356).all():
        raise ValueError("Expected 1,356 distinct 1O6X single mutants.")
    scores = ["ddG_destab_kcal_mol"] + [m + "_raw_destab" for m in MODELS]
    if not np.isfinite(df[scores].to_numpy()).all():
        raise ValueError("Missing or nonfinite measurements or model scores.")
    # Position 1 of the measured construct maps to residue 8 of chain A.
    parts = df.mutation_fasta.str.extract(r"^([A-Z])(\d+)([A-Z])$")
    positions = parts[1].astype(int)
    pdb = parts[0] + (positions + 7).astype(str) + parts[2]
    if not positions.between(1, 72).all() or not pdb.eq(df.pdb_mutation).all():
        raise ValueError("Inconsistent numbering for 1O6X chain A, residues 8–79.")
    return df


def reproduce():
    df = load_case()
    measured = df.ddG_destab_kcal_mol
    exp_rank = measured.rank(method="first").astype(int)
    rows = []
    for model in MODELS:
        raw = df[model + "_raw_destab"].to_numpy()
        calibrated = apply_zero_burial(
            raw, df.mutation_fasta.tolist(), convention="ddg_destab", alpha=1.0
        )
        for regime, scores in (("raw", raw), ("ZB", calibrated)):
            # Model scores alone determine membership. Keep input order for ties.
            idx = np.argsort(scores, kind="stable")[:K]
            rows.append(pd.DataFrame({
                "model": model,
                "regime": regime,
                "rank": np.arange(1, K + 1),
                "mutation": df.mutation_fasta.to_numpy()[idx],
                "ddG": measured.to_numpy()[idx],
                "stabilizing": measured.to_numpy()[idx] < 0,
                "exp_rank": exp_rank.to_numpy()[idx],
            }))
    selected = pd.concat(rows, ignore_index=True)

    # Equal list sizes make the pooled frequencies equal to the three-model mean.
    composition = pd.DataFrame(index=pd.Index(AA_ORDER, name="mutant_aa"))
    for regime in ("raw", "ZB"):
        mutants = selected.loc[selected.regime == regime, "mutation"]
        composition[regime] = mutants.str[-1].value_counts(normalize=True) * 100
    experimental = df.loc[exp_rank <= K, "mutation_fasta"]
    composition["experimental"] = experimental.str[-1].value_counts(normalize=True) * 100
    composition = composition.fillna(0).reset_index()

    keys = ["model", "regime"]
    hits = (selected.assign(in_exp_top50=selected.exp_rank <= K)
            .groupby(keys, sort=False, as_index=False)
            .agg(candidates=("rank", "size"), hits=("stabilizing", "sum"),
                 median_ddG=("ddG", "median"), experimental_top50=("in_exp_top50", "sum")))
    # Each row marks one jump of the empirical cumulative count in panel C.
    curves = selected[keys + ["ddG"]].sort_values(keys + ["ddG"]).reset_index(drop=True)
    curves["cumulative_count"] = curves.groupby(keys).cumcount() + 1
    return composition, hits, selected, curves


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, help="Write figure data and selected lists here.")
    args = parser.parse_args()
    composition, hits, selected, curves = reproduce()
    print("Stabilizing hits among 50 candidates per model")
    print(hits.pivot(index="model", columns="regime", values="hits")[["raw", "ZB"]].to_string())
    if args.output_dir is not None:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        for name, table in [("composition_pct", composition), ("hits", hits),
                            ("top50_by_model", selected), ("cumulative_counts", curves)]:
            table.to_csv(args.output_dir / (name + ".csv"), index=False)


if __name__ == "__main__":
    main()
