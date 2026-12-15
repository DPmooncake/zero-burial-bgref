"""Core zero-burial background reference calibration utilities.

For higher-is-more-favorable natural log-odds scores (convention="fitness"):
    s_cal(wt -> mt) = s_raw(wt -> mt) - alpha * sum_m [ln P_ref(mt_m) - ln P_ref(wt_m)]

For higher-is-more-destabilizing scores (convention="ddg_destab"):
    s_cal(wt -> mt) = s_raw(wt -> mt) + alpha * sum_m [ln P_ref(mt_m) - ln P_ref(wt_m)]
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple, Union

import numpy as np
import pandas as pd

AA20: Tuple[str, ...] = tuple("ACDEFGHIKLMNPQRSTVWY")
AA20_SET = frozenset(AA20)
# Accept optional PDB insertion code (e.g., 'A52aG' or 'A52AG') as well as standard 'A42W'.
_MUT_RE = re.compile(r"^([A-Za-z])(-?\d+)([A-Za-z]?)([A-Za-z])$")
_REF_CSV = Path(__file__).resolve().parent / "zero_burial_20aa.csv"

_REF_PROB_COLS = {
    "zero_burial": "p0_zero_burial",
    "global_freq": "p_global_freq",
    "mobidb": "p_mobidb_disorder",
    "cath_surface_rsa05": "p_cath_surface_rsa05",
    "proteinmpnn_l1": "p_proteinmpnn_l1",
    "esmif1_l1": "p_esmif1_l1",
}


def load_reference(
    name: str = "zero_burial",
    ref_csv: Union[str, Path, None] = None,
) -> Dict[str, float]:
    """Load natural-log amino-acid reference probabilities ln P_ref(a) for all 20 standard AAs.

    Parameters
    ----------
    name : {"zero_burial", "global_freq", "mobidb", "cath_surface_rsa05", "proteinmpnn_l1", "esmif1_l1"}
        Statistical reference distribution to load.
    ref_csv : path-like, optional
        Custom reference CSV path. Defaults to the bundled CATH v4.3 Table S3 file.

    Returns
    -------
    dict[str, float]
        Mapping from 1-letter amino-acid code to ln P_ref(a).
    """
    if name not in _REF_PROB_COLS:
        raise ValueError(f"Unknown reference '{name}'. Choose from {sorted(_REF_PROB_COLS)}.")
    csv_path = Path(ref_csv) if ref_csv is not None else _REF_CSV
    df = pd.read_csv(csv_path)
    if name == "zero_burial" and "ln_p0_zero_burial" in df.columns:
        out = {str(r["aa"]).upper(): float(r["ln_p0_zero_burial"]) for _, r in df.iterrows()}
    else:
        col = _REF_PROB_COLS[name]
        out = {str(r["aa"]).upper(): float(np.log(float(r[col]))) for _, r in df.iterrows()}
    missing = AA20_SET - set(out.keys())
    if missing:
        raise ValueError(f"Reference file {csv_path} is missing amino acids: {sorted(missing)}")
    if len(df) != 20 or not np.isfinite(list(out.values())).all():
        raise ValueError("A reference must contain one finite log probability per standard amino acid.")
    return out


def parse_mutation_string(mutation: object, sep: str = ":") -> List[Tuple[str, int, str]]:
    """Parse a single ('A42W') or multi-point ('A42W:G55C') mutation string.

    Returns a list of (wt, pos, mt) tuples. Wild-type or missing entries ('WT', '', None, NaN) return [].
    """
    if mutation is None or (isinstance(mutation, float) and np.isnan(mutation)):
        return []
    text = str(mutation).strip()
    if not text or text.upper() == "WT":
        return []
    tokens = [tok.strip() for tok in text.split(sep) if tok.strip()]
    parsed: List[Tuple[str, int, str]] = []
    for tok in tokens:
        m = _MUT_RE.match(tok)
        if m is None:
            raise ValueError(f"Invalid mutation token '{tok}' in '{mutation}'. Expected format like 'A42W'.")
        wt, pos_str, _icode, mt = m.group(1).upper(), m.group(2), m.group(3), m.group(4).upper()
        if wt not in AA20_SET or mt not in AA20_SET:
            raise ValueError(f"Non-standard amino acid in token '{tok}'. Expected standard 20 AAs.")
        parsed.append((wt, int(pos_str), mt))
    return parsed


def compute_background_offset(
    mutations: Union[str, Sequence[str], Iterable[str]],
    reference: Union[str, Dict[str, float]] = "zero_burial",
    sep: str = ":",
) -> Union[float, np.ndarray]:
    """Compute additive natural-log background offset sum_m [ln P_ref(mt_m) - ln P_ref(wt_m)]."""
    ln_p = load_reference(reference) if isinstance(reference, str) else reference
    if isinstance(mutations, str):
        parsed = parse_mutation_string(mutations, sep=sep)
        return float(sum(ln_p[mt] - ln_p[wt] for wt, _, mt in parsed))

    offsets = []
    for mut in mutations:
        parsed = parse_mutation_string(mut, sep=sep)
        offsets.append(sum(ln_p[mt] - ln_p[wt] for wt, _, mt in parsed))
    return np.asarray(offsets, dtype=np.float64)


def apply_zero_burial(
    scores: Union[float, Sequence[float], np.ndarray],
    mutations: Union[str, Sequence[str], Iterable[str]],
    convention: str = "fitness",
    alpha: float = 1.0,
    reference: Union[str, Dict[str, float]] = "zero_burial",
    sep: str = ":",
) -> Union[float, np.ndarray]:
    """Apply label-free additive zero-burial background correction to un-averaged natural log-odds scores.

    Parameters
    ----------
    scores : float or array-like
        Raw un-averaged natural log-odds scores from a self-supervised protein model.
    mutations : str or sequence of str
        Single-point ('A42W') or multi-point ('A42W:G55C') mutation strings aligned with `scores`.
    convention : {"fitness", "ddg_destab"}, default="fitness"
        - "fitness": higher score = more favorable / more stable (subtracts alpha * delta_B).
        - "ddg_destab": higher score = more destabilizing (adds alpha * delta_B).
    alpha : float, default=1.0
        Fixed unit scaling factor (default 1.0 requires zero tuning).
    reference : str or dict, default="zero_burial"
        Reference name (see `load_reference`) or custom ln P_ref dict.
    sep : str, default=":"
        Delimiter separating substitutions in multi-point mutation strings.
    """
    if convention not in ("fitness", "ddg_destab"):
        raise ValueError("convention must be 'fitness' or 'ddg_destab'.")

    if not np.isfinite(float(alpha)) or not np.isfinite(np.asarray(scores, dtype=np.float64)).all():
        raise ValueError("Scores and alpha must be finite.")
    sign = -1.0 if convention == "fitness" else +1.0
    delta_b = compute_background_offset(mutations, reference=reference, sep=sep)

    if isinstance(mutations, str):
        arr = np.asarray(scores, dtype=np.float64)
        if arr.ndim == 0:
            return float(arr) + sign * float(alpha) * float(delta_b)
        if arr.shape == (1,):
            return arr + sign * float(alpha) * float(delta_b)
        raise ValueError(
            f"Length mismatch: scores has shape {arr.shape}, but mutations is a single string."
        )

    arr = np.asarray(scores, dtype=np.float64)
    if arr.shape != delta_b.shape:
        raise ValueError(f"Length mismatch: scores has shape {arr.shape}, mutations has shape {delta_b.shape}.")
    return arr + sign * float(alpha) * delta_b


def apply_to_csv(
    input_csv: Union[str, Path],
    output_csv: Union[str, Path],
    score_col: str,
    mutation_col: str = "mutant",
    convention: str = "fitness",
    alpha: float = 1.0,
    reference: str = "zero_burial",
    out_col: Union[str, None] = None,
    sep: str = ":",
) -> pd.DataFrame:
    """Apply zero-burial correction to a CSV table of mutation scores and write output CSV."""
    df = pd.read_csv(input_csv)
    if mutation_col not in df.columns:
        raise KeyError(f"Mutation column '{mutation_col}' not found in {input_csv}.")
    if score_col not in df.columns:
        raise KeyError(f"Score column '{score_col}' not found in {input_csv}.")

    target_col = out_col or f"{score_col}_{reference}"
    df[target_col] = apply_zero_burial(
        df[score_col].to_numpy(dtype=np.float64),
        df[mutation_col].fillna("").astype(str).tolist(),
        convention=convention,
        alpha=alpha,
        reference=reference,
        sep=sep,
    )
    out_path = Path(output_csv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)
    return df


def main(argv: Union[Sequence[str], None] = None) -> None:
    parser = argparse.ArgumentParser(
        prog="python -m bgref",
        description="Apply label-free zero-burial background correction to protein mutation scores.",
    )
    parser.add_argument("--input", "-i", required=True, help="Input CSV containing mutations and raw scores.")
    parser.add_argument("--output", "-o", required=True, help="Output CSV path.")
    parser.add_argument("--score-col", required=True, help="Column name of raw un-averaged natural log-odds scores.")
    parser.add_argument("--mutation-col", default="mutant", help="Column name of mutation strings (default: mutant).")
    parser.add_argument(
        "--convention",
        choices=("fitness", "ddg_destab"),
        default="fitness",
        help="Score direction: 'fitness' (higher=more stable) or 'ddg_destab' (higher=more destabilizing).",
    )
    parser.add_argument(
        "--reference",
        choices=tuple(_REF_PROB_COLS.keys()),
        default="zero_burial",
        help="Reference distribution (default: zero_burial).",
    )
    parser.add_argument("--alpha", type=float, default=1.0, help="Scaling factor (default: 1.0).")
    parser.add_argument("--sep", default=":", help="Multi-mutant separator (default: ':').")
    parser.add_argument("--out-col", default=None, help="Optional output column name.")
    args = parser.parse_args(argv)

    df = apply_to_csv(
        input_csv=args.input,
        output_csv=args.output,
        score_col=args.score_col,
        mutation_col=args.mutation_col,
        convention=args.convention,
        alpha=args.alpha,
        reference=args.reference,
        out_col=args.out_col,
        sep=args.sep,
    )
    out_col = args.out_col or f"{args.score_col}_{args.reference}"
    print(f"Wrote {len(df)} corrected variants to {args.output} (column '{out_col}').")
