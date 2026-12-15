"""Reproduce the label-free CATH v4.3 zero-burial statistical reference P0(a).

Input modes:
1. Fast exact verification from the bundled CATH empirical burial histogram:
       python scripts/fit_zero_burial_cath.py \
           --from-bins data/reference/cath_burial_bins.csv \
           --verify bgref/zero_burial_20aa.csv

2. Re-bin a preprocessed single-chain graph export with --coordinate-cache (see README).
3. From-scratch estimation directly over a directory of CATH domain PDB structures:
       python scripts/fit_zero_burial_cath.py \
           --pdb-dir /path/to/cath_s40_pdbs \
           --split-file splits/cath_s40_all_ids.txt \
           --output zero_burial_fitted.csv
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

AA20: Tuple[str, ...] = tuple("ACDEFGHIKLMNPQRSTVWY")
AA_TO_IDX: Dict[str, int] = {a: i for i, a in enumerate(AA20)}
THREE_TO_ONE: Dict[str, str] = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "MSE": "M",
}


def parse_pdb_ca(pdb_path: Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extract (aa_idx, ca_xyz, res_idx, chain_id) for standard residues (and HETATM MSE -> M) with finite CA atoms."""
    seen = set()
    aa_list: List[int] = []
    coords: List[List[float]] = []
    ridx_list: List[int] = []
    chain_list: List[str] = []

    with pdb_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("ENDMDL") and aa_list:
                break
            is_atom = line.startswith("ATOM  ")
            is_hetatm = line.startswith("HETATM")
            if not (is_atom or is_hetatm):
                continue
            if line[12:16].strip() != "CA":
                continue
            altloc = line[16].strip()
            if altloc not in ("", "A", "1"):
                continue
            resname = line[17:20].strip().upper()
            if is_hetatm and resname != "MSE":
                continue
            aa = THREE_TO_ONE.get(resname)
            if aa is None:
                continue
            chain = line[21].strip() or "A"
            resseq_str = line[22:26].strip()
            icode = line[26].strip()
            key = (chain, resseq_str, icode)
            if key in seen:
                continue
            try:
                int(resseq_str)  # validate the author residue identifier
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue
            if not (np.isfinite(x) and np.isfinite(y) and np.isfinite(z)):
                continue
            seen.add(key)
            aa_list.append(AA_TO_IDX[aa])
            coords.append([x, y, z])
            ridx_list.append(len(ridx_list))  # contiguous domain order, independent of PDB numbering
            chain_list.append(chain)

    if not aa_list:
        return (
            np.empty(0, dtype=np.int64),
            np.empty((0, 3), dtype=np.float64),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=object),
        )
    return (
        np.asarray(aa_list, dtype=np.int64),
        np.asarray(coords, dtype=np.float64),
        np.asarray(ridx_list, dtype=np.int64),
        np.asarray(chain_list, dtype=object),
    )


def compute_n_soft(
    ca_xyz: np.ndarray,
    res_idx: np.ndarray,
    chain_id: np.ndarray,
    rc: float = 8.0,
    tau: float = 1.0,
    min_seq_sep: int = 3,
) -> np.ndarray:
    """Compute continuous non-local C-alpha soft contact density n_soft(i)."""
    diff = ca_xyz[:, None, :] - ca_xyz[None, :, :]
    dmat = np.sqrt(np.sum(diff * diff, axis=-1))
    same_chain = chain_id[:, None] == chain_id[None, :]
    nonlocal_mask = (~same_chain) | (np.abs(res_idx[:, None] - res_idx[None, :]) >= min_seq_sep)
    # Numerically stable sigmoid 1 / (1 + exp((d - rc) / tau)) over non-local pairs
    z = np.clip((dmat - rc) / tau, -60.0, 60.0)
    contrib = np.where(nonlocal_mask, 1.0 / (1.0 + np.exp(z)), 0.0)
    return contrib.sum(axis=1)


def fit_wls_from_histogram(
    hist_counts: np.ndarray,
    bin_width: float = 0.25,
    max_center: float = 6.0,
    min_bin_total: float = 500.0,
) -> pd.DataFrame:
    """Fit weighted least squares of Laplace-smoothed ln P(a | n_soft) and extrapolate to n_soft -> 0."""
    n_aa, n_bins = hist_counts.shape
    if n_aa != 20:
        raise ValueError(f"Expected 20 amino-acid rows, got {n_aa}.")

    bin_centers = np.arange(n_bins, dtype=np.float64) * bin_width + 0.5 * bin_width
    tot_per_bin = hist_counts.sum(axis=0)
    fit_mask = (bin_centers <= max_center) & (tot_per_bin >= min_bin_total)
    if int(fit_mask.sum()) < 2:
        raise RuntimeError("Fewer than 2 valid bins satisfy max_center and min_bin_total.")

    x_fit = bin_centers[fit_mask]
    w_fit = np.sqrt(tot_per_bin[fit_mask])
    design = np.vstack([np.ones_like(x_fit), x_fit]).T

    intercepts = np.zeros(20, dtype=np.float64)
    slopes = np.zeros(20, dtype=np.float64)
    for aa_i in range(20):
        y_bin = np.log((hist_counts[aa_i, fit_mask] + 0.5) / (tot_per_bin[fit_mask] + 10.0))
        coef, *_ = np.linalg.lstsq(design * w_fit[:, None], y_bin * w_fit, rcond=None)
        intercepts[aa_i] = float(coef[0])
        slopes[aa_i] = float(coef[1])

    p0 = np.exp(intercepts)
    p0 /= p0.sum()
    ln_p0 = np.log(p0)
    neg_ln_p0 = -ln_p0
    neg_ln_p0_centered = neg_ln_p0 - neg_ln_p0.mean()

    counts_all = hist_counts.sum(axis=1)
    p_global = counts_all / counts_all.sum()

    return pd.DataFrame({
        "aa": list(AA20),
        "p0_zero_burial": p0,
        "ln_p0_zero_burial": ln_p0,
        "neg_ln_p0_centered": neg_ln_p0_centered,
        "cath_burial_slope_beta": slopes,
        "p_global_freq": p_global,
    })


def load_histogram_from_bins_csv(bins_csv: Path, n_bins: int = 41) -> np.ndarray:
    """Load 20 x n_bins count matrix from cath_empirical_burial_bins.csv."""
    df = pd.read_csv(bins_csv)
    hist = np.zeros((20, n_bins), dtype=np.float64)
    for row in df.itertuples(index=False):
        aa_i = AA_TO_IDX[str(row.aa).upper()]
        b_i = int(row.bin_idx)
        if 0 <= b_i < n_bins:
            hist[aa_i, b_i] = float(row.count)
    return hist


def build_histogram_from_pdb_dir(
    pdb_dir: Path,
    split_file: Optional[Path] = None,
    n_bins: int = 41,
    bin_width: float = 0.25,
    rc: float = 8.0,
    tau: float = 1.0,
) -> Tuple[np.ndarray, int]:
    """Scan PDB structures and accumulate the 20 x n_bins empirical burial histogram."""
    if split_file is not None:
        ids = [ln.strip() for ln in split_file.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if len(set(ids)) != len(ids):
            raise ValueError("Duplicate split identifiers")
        pdb_paths = []
        missing_ids = []
        for uid in ids:
            found_path = None
            for cand in (pdb_dir / f"{uid}.pdb", pdb_dir / f"{uid}.ent", pdb_dir / uid):
                if cand.is_file():
                    found_path = cand
                    break
            if found_path is None and uid in ("1vwxG01", "1vwxH02"):
                for suffix in ("", ".pdb", ".ent"):
                    candidate = pdb_dir / (uid.lower() + suffix)
                    if candidate.is_file():
                        found_path = candidate
                        break
            if found_path is not None:
                pdb_paths.append(found_path)
            else:
                missing_ids.append(uid)
        if missing_ids:
            sample = ", ".join(missing_ids[:5])
            raise FileNotFoundError(
                f"{len(missing_ids)}/{len(ids)} domain IDs from {split_file} were not found "
                f"in {pdb_dir} (examples: {sample})."
            )
    else:
        pdb_paths = sorted(pdb_dir.glob("*.pdb"))

    if not pdb_paths:
        raise FileNotFoundError(f"No PDB files found in {pdb_dir}.")

    hist = np.zeros((20, n_bins), dtype=np.float64)
    n_used = 0
    for idx, pdb_path in enumerate(pdb_paths, 1):
        aa_idx, ca_xyz, res_idx, chain_id = parse_pdb_ca(pdb_path)
        if len(aa_idx) == 0:
            raise ValueError(f"No usable CA atoms: {pdb_path}")
        n_soft = compute_n_soft(ca_xyz, res_idx, chain_id, rc=rc, tau=tau)
        b_idx = np.clip((n_soft / bin_width).astype(np.int64), 0, n_bins - 1)
        np.add.at(hist, (aa_idx, b_idx), 1.0)
        n_used += 1
        if idx % 2000 == 0:
            print(f"Processed {idx}/{len(pdb_paths)} structures...")
    return hist, n_used


def histogram_from_cache(path: Path) -> np.ndarray:
    """Re-bin a single-chain CATH graph export using the original float32 operations."""
    import torch

    torch.set_num_threads(1)
    with np.load(path, allow_pickle=False) as archive:
        data, lengths = archive["data"], archive["lengths"]
    if (lengths.ndim != 1 or lengths.dtype.kind not in "iu" or np.any(lengths <= 0)
            or data.shape != (int(lengths.sum()), 7) or not np.isfinite(data).all()):
        raise ValueError("Invalid coordinate cache")
    hist = np.zeros((20, 41), dtype=np.int64)
    for domain in np.split(data, np.cumsum(lengths)[:-1]):
        aa = domain[:, 6].astype(np.int64)
        if (not np.array_equal(aa, domain[:, 6]) or aa.min() < 0 or aa.max() >= 20
                or not np.all(domain[:, 5] == domain[0, 5])
                or not np.all(np.diff(domain[:, 3]) == 1)):
            raise ValueError("Expected a contiguous single-chain domain with 20-AA indices")
        xyz = torch.tensor(domain[:, :3], dtype=torch.float32)
        pos = torch.arange(len(domain))
        mask = (pos[:, None] - pos).abs() >= 3
        weights = torch.sigmoid(8 - torch.cdist(xyz, xyz))
        contacts = torch.where(mask, weights, 0).sum(1).numpy()
        bins = np.minimum((contacts * 4).astype(np.int64), 40)
        np.add.at(hist, (aa, bins), 1)
    print(f"Read {len(lengths):,} domains and {len(data):,} residues.")
    return hist


def main() -> None:
    parser = argparse.ArgumentParser(description="Fit the label-free CATH zero-burial reference P0(a).")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--from-bins", type=Path, help="Precomputed empirical burial histogram CSV.")
    group.add_argument("--coordinate-cache", type=Path, help="Single-chain NPZ graph export (requires torch).")
    group.add_argument("--pdb-dir", type=Path, help="Directory of CATH PDB structures.")
    parser.add_argument("--split-file", type=Path, default=None, help="Optional domain ID list for --pdb-dir.")
    parser.add_argument("--output", "-o", type=Path, default=None, help="Optional output CSV path.")
    parser.add_argument("--verify", type=Path, default=None, help="Compare fitted values against reference CSV.")
    args = parser.parse_args()
    if args.split_file is not None and args.pdb_dir is None:
        parser.error("--split-file requires --pdb-dir")

    if args.from_bins is not None:
        hist = load_histogram_from_bins_csv(args.from_bins)
        print(f"Loaded empirical burial histogram from {args.from_bins} ({int(hist.sum()):,} residues).")
    elif args.coordinate_cache is not None:
        hist = histogram_from_cache(args.coordinate_cache)
    else:
        hist, n_used = build_histogram_from_pdb_dir(args.pdb_dir, split_file=args.split_file)
        print(f"Accumulated histogram over {n_used:,} structures ({int(hist.sum()):,} residues).")

    if args.verify is not None:
        published = Path(__file__).resolve().parents[1] / "data" / "reference"
        expected = load_histogram_from_bins_csv(published / "cath_burial_bins.csv")
        if not np.array_equal(hist, expected):
            raise ValueError(f"{np.count_nonzero(hist != expected)} histogram cells differ from the published counts")

    fitted = fit_wls_from_histogram(hist)
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        fitted.to_csv(args.output, index=False)
        print(f"Wrote fitted reference to {args.output}")

    if args.verify is not None:
        ref = pd.read_csv(args.verify).set_index("aa").loc[list(AA20)].reset_index()
        max_p0_err = float(np.max(np.abs(fitted["p0_zero_burial"] - ref["p0_zero_burial"])))
        max_ln_err = float(np.max(np.abs(fitted["ln_p0_zero_burial"] - ref["ln_p0_zero_burial"])))
        max_beta_err = float(np.max(np.abs(fitted["cath_burial_slope_beta"] - ref["cath_burial_slope_beta"])))
        print(
            f"Verification vs. {args.verify}: "
            f"max|dP0|={max_p0_err:.2e}, max|dlnP0|={max_ln_err:.2e}, max|dbeta|={max_beta_err:.2e}"
        )
        if not max(max_p0_err, max_ln_err, max_beta_err) < 1e-10:
            raise ValueError("Verification failed")
        print("PASS: Exact numerical reproduction of Table S3 zero-burial reference confirmed.")
    else:
        print(fitted.sort_values("ln_p0_zero_burial", ascending=False).to_string(index=False))


if __name__ == "__main__":
    main()
