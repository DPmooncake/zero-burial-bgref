"""Reproduce direct CATH v4.3 full-atom surface RSA amino-acid reference distributions.

Supports two modes:
1. Fast exact verification from the bundled CATH v4.3 full-atom RSA histogram
   (32,755 CATH v4.3 S40 domains; 5,080,472 standard residues):
       python scripts/fit_cath_rsa_surface.py \
           --from-bins data/reference/cath_rsa_bins.csv \
           --verify data/reference/cath_rsa_reference_20aa.csv

2. From-scratch Shrake-Rupley SASA/RSA computation over CATH PDB files
   (requires Biopython):
       python scripts/fit_cath_rsa_surface.py \
           --pdb-dir /path/to/cath_s40_pdbs \
           --split-file splits/cath_s40_all_ids.txt \
           --output cath_rsa_recomputed.csv
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd

AA20: Tuple[str, ...] = tuple("ACDEFGHIKLMNPQRSTVWY")
AA_TO_IDX: Dict[str, int] = {a: i for i, a in enumerate(AA20)}
THREE_TO_ONE: Dict[str, str] = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}
# Tien et al. (PLOS ONE 2013) theoretical maximum allowed solvent accessibility (A^2)
TIEN_MAX_ASA: Dict[str, float] = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

# Expected non-hydrogen heavy-atom count per standard amino acid (excluding C-terminal OXT)
EXPECTED_HEAVY_ATOMS: Dict[str, int] = {
    "A": 5, "R": 11, "N": 8, "D": 8, "C": 6,
    "E": 9, "Q": 9, "G": 4, "H": 10, "I": 8,
    "L": 8, "K": 9, "M": 8, "F": 11, "P": 7,
    "S": 6, "T": 7, "W": 14, "Y": 12, "V": 7,
}

RSA_THRESHOLDS: Tuple[Tuple[str, float], ...] = (
    ("p_rsa_ge_5", 0.5),
    ("p_rsa_ge_6", 0.6),
    ("p_rsa_ge_7", 0.7),
    ("p_rsa_ge_8", 0.8),
    ("p_rsa_ge_9", 0.9),
)


def load_rsa_histogram(bins_csv: Path) -> Tuple[np.ndarray, np.ndarray]:
    """Load 20 x n_bins count matrix and bin lower bounds from cath_all_rsa_bins.csv."""
    df = pd.read_csv(bins_csv)
    n_bins = int(df["bin_idx"].max()) + 1
    hist = np.zeros((20, n_bins), dtype=np.float64)
    rsa_lo = np.zeros(n_bins, dtype=np.float64)
    for row in df.itertuples(index=False):
        aa_i = AA_TO_IDX[str(row.aa).upper()]
        b_i = int(row.bin_idx)
        hist[aa_i, b_i] = float(row.count)
        rsa_lo[b_i] = float(row.rsa_lo)
    return hist, rsa_lo


def compute_surface_frequencies(hist: np.ndarray, rsa_lo: np.ndarray) -> pd.DataFrame:
    """Compute Laplace-smoothed (+0.5) surface amino-acid frequencies across RSA cutoffs."""
    out: Dict[str, object] = {"aa": list(AA20)}
    for col, thr in RSA_THRESHOLDS:
        mask = rsa_lo >= (thr - 1e-9)
        counts = hist[:, mask].sum(axis=1)
        probs = (counts + 0.5) / (counts.sum() + 10.0)
        out[col] = probs
    return pd.DataFrame(out)


def build_rsa_histogram_from_pdb_dir(
    pdb_dir: Path,
    split_file: Optional[Path] = None,
    n_bins: int = 20,
    probe_radius: float = 1.4,
    n_points: int = 100,
) -> Tuple[np.ndarray, np.ndarray, int]:
    """Compute full-atom Shrake-Rupley RSA histograms over a directory of CATH PDB files."""
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley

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

    parser = PDBParser(QUIET=True)
    sr = ShrakeRupley(probe_radius=probe_radius, n_points=n_points)
    hist = np.zeros((20, n_bins), dtype=np.float64)
    rsa_lo = np.arange(n_bins, dtype=np.float64) / n_bins
    n_used = 0

    for idx, pdb_path in enumerate(pdb_paths, 1):
        try:
            struct = parser.get_structure(pdb_path.stem, str(pdb_path))
            model = next(iter(struct))
            # Remove HETATM / non-standard residues before SASA so ligands and waters do not occlude protein atoms.
            for chain in list(model):
                for res in list(chain):
                    if res.id[0] != " " or res.get_resname().strip().upper() not in THREE_TO_ONE:
                        chain.detach_child(res.id)
                if len(chain) == 0:
                    model.detach_child(chain.id)
            if len(model) == 0:
                print(f"No standard residues: {pdb_path}")
                continue
            sr.compute(model, level="R")
        except Exception as exc:
            raise RuntimeError(f"Failed to compute RSA: {pdb_path}") from exc
        found = False
        for chain in model:
            for res in chain:
                aa = THREE_TO_ONE.get(res.get_resname().strip().upper())
                if aa is None:
                    continue
                n_heavy = sum(
                    1 for atom in res.get_atoms()
                    if (atom.element or "").strip().upper() != "H" and atom.get_name().strip() != "OXT"
                )
                if n_heavy < EXPECTED_HEAVY_ATOMS[aa]:
                    continue
                sasa = getattr(res, "sasa", None)
                if sasa is None or not np.isfinite(sasa):
                    continue
                rsa = float(np.clip(sasa / TIEN_MAX_ASA[aa], 0.0, 1.0))
                b_i = min(int(rsa * n_bins), n_bins - 1)
                hist[AA_TO_IDX[aa], b_i] += 1.0
                found = True
        if found:
            n_used += 1
        else:
            print(f"No eligible full-atom residues: {pdb_path}")
        if idx % 2000 == 0:
            print(f"Processed {idx}/{len(pdb_paths)} structures...")
    return hist, rsa_lo, n_used


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce direct CATH surface RSA reference distributions.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--from-bins", type=Path, help="Precomputed CATH RSA histogram CSV.")
    group.add_argument("--pdb-dir", type=Path, help="Directory of full-atom CATH PDB structures.")
    parser.add_argument("--split-file", type=Path, default=None, help="Optional domain ID list for --pdb-dir.")
    parser.add_argument("--output", "-o", type=Path, default=None, help="Optional output CSV path.")
    parser.add_argument("--verify", type=Path, default=None, help="Verify against cath_rsa_reference_20aa.csv.")
    args = parser.parse_args()
    if args.split_file is not None and args.pdb_dir is None:
        parser.error("--split-file requires --pdb-dir")

    if args.from_bins is not None:
        hist, rsa_lo = load_rsa_histogram(args.from_bins)
        print(f"Loaded CATH RSA histogram from {args.from_bins} ({int(hist.sum()):,} residues).")
    else:
        hist, rsa_lo, n_used = build_rsa_histogram_from_pdb_dir(args.pdb_dir, split_file=args.split_file)
        print(f"Computed full-atom RSA over {n_used:,} structures ({int(hist.sum()):,} residues).")

    if args.verify is not None:
        published = Path(__file__).resolve().parents[1] / "data" / "reference"
        expected = load_rsa_histogram(published / "cath_rsa_bins.csv")[0]
        if not np.array_equal(hist, expected):
            raise ValueError(f"{np.count_nonzero(hist != expected)} histogram cells differ from the published counts")

    fitted = compute_surface_frequencies(hist, rsa_lo)
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        fitted.to_csv(args.output, index=False)
        print(f"Wrote CATH RSA surface reference to {args.output}")

    if args.verify is not None:
        ref = pd.read_csv(args.verify).set_index("aa").loc[list(AA20)].reset_index()
        max_errs = {}
        for col, _ in RSA_THRESHOLDS:
            max_errs[col] = float(np.max(np.abs(fitted[col] - ref[col])))
        summary = ", ".join(f"{k}={v:.2e}" for k, v in max_errs.items())
        print(f"Verification vs. {args.verify}: {summary}")
        if not all(v < 1e-10 for v in max_errs.values()):
            raise ValueError(f"Verification failed: {max_errs}")
        print("PASS: Exact numerical reproduction of CATH surface RSA distributions confirmed.")
    else:
        print(fitted.to_string(index=False))


if __name__ == "__main__":
    main()
