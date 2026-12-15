"""Rebuild Table S8 from the published FireProt (HF) per-method sweep."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

STABILITY = Path(__file__).resolve().parents[1] / "data" / "stability"
GROUPS = {"Self-supervised": 16, "Supervised": 6, "Biophysical": 2}


def summarize(sweep):
    grid = np.arange(41) / 40
    if set(sweep.group) != set(GROUPS) or sweep.model.nunique() != 24:
        raise ValueError("Expected the three Table S8 groups and 24 distinct methods")
    if sweep.isna().any().any() or not np.isfinite(sweep.select_dtypes("number")).all().all():
        raise ValueError("Missing or nonfinite sweep data")
    for col in ["raw", "native_delta", "ratio", "group"]:
        if sweep.groupby("model")[col].nunique().ne(1).any():
            raise ValueError(f"Inconsistent {col} within a method")
    rows = []
    for group, n in GROUPS.items():
        data = sweep[sweep.group == group]
        matrix = data.pivot(index="lambda_sd", columns="model", values="delta")
        if matrix.shape != (41, n) or not np.allclose(matrix.index, grid, atol=1e-12, rtol=0):
            raise ValueError(f"Invalid grid or group size for {group}")
        if matrix.isna().any().any() or not np.allclose(matrix.iloc[0], 0, atol=1e-12):
            raise ValueError(f"Incomplete sweep or invalid baseline for {group}")
        for strength, values in matrix.iterrows():
            rows.append((group, n, "fixed_lambda", strength, values.mean(), values.min(), values.max()))
        best = matrix.max(axis=0)
        rows.append((group, n, "model_specific_maximum", np.nan, best.mean(), best.min(), best.max()))
    return pd.DataFrame(rows, columns=[
        "group", "n_methods", "statistic", "lambda_sd", "mean_delta_rho", "min_delta_rho", "max_delta_rho"
    ])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=STABILITY / "fireprot_hf_scale_matched_24models.csv")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.input.resolve() == args.output.resolve():
        parser.error("Choose an output distinct from the input")
    summarize(pd.read_csv(args.input)).to_csv(args.output, index=False)
