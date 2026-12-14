"""Unit and reproducibility tests for the `bgref` package and bundled CATH references."""

from __future__ import annotations

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from bgref import (
    AA20,
    apply_to_csv,
    apply_zero_burial,
    compute_background_offset,
    load_reference,
    parse_mutation_string,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


class TestBgrefCore(unittest.TestCase):
    def test_load_all_bundled_references(self) -> None:
        for name in (
            "zero_burial",
            "global_freq",
            "mobidb",
            "cath_surface_rsa05",
            "proteinmpnn_l1",
            "esmif1_l1",
        ):
            ln_p = load_reference(name)
            self.assertEqual(set(ln_p.keys()), set(AA20))
            probs = np.exp(list(ln_p.values()))
            self.assertAlmostEqual(float(probs.sum()), 1.0, places=5)
        with self.assertRaises(ValueError):
            load_reference("nonexistent_ref")

    def test_parse_mutation_string(self) -> None:
        self.assertEqual(parse_mutation_string("A42W"), [("A", 42, "W")])
        self.assertEqual(parse_mutation_string("A52aG"), [("A", 52, "G")])
        self.assertEqual(parse_mutation_string("A52AG"), [("A", 52, "G")])
        self.assertEqual(parse_mutation_string("G10W:D25C"), [("G", 10, "W"), ("D", 25, "C")])
        self.assertEqual(parse_mutation_string("WT"), [])
        self.assertEqual(parse_mutation_string(""), [])
        self.assertEqual(parse_mutation_string(None), [])
        self.assertEqual(parse_mutation_string(float("nan")), [])
        with self.assertRaises(ValueError):
            parse_mutation_string("bad_token")
        with self.assertRaises(ValueError):
            parse_mutation_string("X10A")

    def test_conventions_and_additivity(self) -> None:
        d1 = compute_background_offset("G10W")
        d2 = compute_background_offset("D25C")
        d12 = compute_background_offset("G10W:D25C")
        self.assertAlmostEqual(d12, d1 + d2, places=12)

        raw = -2.5
        fit = apply_zero_burial(raw, "G10W", convention="fitness", alpha=1.0)
        ddg = apply_zero_burial(-raw, "G10W", convention="ddg_destab", alpha=1.0)
        self.assertAlmostEqual(fit, -ddg, places=12)

        # Single-element sequence paired with a single mutation string
        fit_arr = apply_zero_burial([raw], "G10W", convention="fitness", alpha=1.0)
        self.assertEqual(fit_arr.shape, (1,))
        self.assertAlmostEqual(float(fit_arr[0]), fit, places=12)
        with self.assertRaises(ValueError):
            apply_zero_burial([raw, raw], "G10W", convention="fitness", alpha=1.0)

    def test_parse_pdb_ca_stops_at_endmdl(self) -> None:
        sys.path.insert(0, str(REPO_ROOT / "scripts"))
        try:
            from fit_zero_burial_cath import parse_pdb_ca
        finally:
            sys.path.pop(0)
        pdb_text = (
            "MODEL        1\n"
            "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C\n"
            "ENDMDL\n"
            "MODEL        2\n"
            "ATOM      2  CA  GLY A   2       5.000   0.000   0.000  1.00 10.00           C\n"
            "ENDMDL\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            pdb_path = Path(tmpdir) / "multi_model.pdb"
            pdb_path.write_text(pdb_text, encoding="utf-8")
            aa_idx, ca_xyz, _, _ = parse_pdb_ca(pdb_path)
            self.assertEqual(len(aa_idx), 1)
            self.assertEqual(ca_xyz.shape, (1, 3))

    def test_epistasis_algebraic_invariance(self) -> None:
        raw_i, raw_j, raw_ij = -1.2, -0.8, -2.7
        cal = apply_zero_burial(
            [raw_i, raw_j, raw_ij],
            ["G10W", "D25C", "G10W:D25C"],
            convention="fitness",
            alpha=1.0,
        )
        epi_raw = raw_ij - raw_i - raw_j
        epi_cal = float(cal[2] - cal[0] - cal[1])
        self.assertAlmostEqual(epi_cal, epi_raw, places=12)

    def test_csv_and_cli_roundtrip_with_wt_and_empty_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            in_csv = Path(tmpdir) / "in.csv"
            out_csv = Path(tmpdir) / "out.csv"
            cli_csv = Path(tmpdir) / "cli_out.csv"
            df_in = pd.DataFrame({
                "mutant": ["G10W", "G10W:D25C", "WT", ""],
                "raw_score": [-3.1, -5.8, 0.0, 0.0],
            })
            df_in.to_csv(in_csv, index=False)

            df_out = apply_to_csv(in_csv, out_csv, score_col="raw_score", convention="fitness")
            self.assertIn("raw_score_zero_burial", df_out.columns)
            self.assertAlmostEqual(float(df_out.loc[2, "raw_score_zero_burial"]), 0.0, places=12)
            self.assertAlmostEqual(float(df_out.loc[3, "raw_score_zero_burial"]), 0.0, places=12)

            res = subprocess.run(
                [
                    sys.executable, "-m", "bgref",
                    "--input", str(in_csv),
                    "--output", str(cli_csv),
                    "--score-col", "raw_score",
                    "--convention", "fitness",
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertIn("Wrote 4 corrected variants", res.stdout)
            df_cli = pd.read_csv(cli_csv)
            np.testing.assert_allclose(
                df_out["raw_score_zero_burial"].to_numpy(),
                df_cli["raw_score_zero_burial"].to_numpy(),
                atol=1e-12,
            )

    def test_reproduce_bundled_cath_references(self) -> None:
        res_zb = subprocess.run(
            [
                sys.executable,
                str(REPO_ROOT / "scripts" / "fit_zero_burial_cath.py"),
                "--from-bins",
                str(REPO_ROOT / "data" / "reference" / "cath_burial_bins.csv"),
                "--verify",
                str(REPO_ROOT / "bgref" / "zero_burial_20aa.csv"),
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertIn("PASS", res_zb.stdout)

        res_rsa = subprocess.run(
            [
                sys.executable,
                str(REPO_ROOT / "scripts" / "fit_cath_rsa_surface.py"),
                "--from-bins",
                str(REPO_ROOT / "data" / "reference" / "cath_rsa_bins.csv"),
                "--verify",
                str(REPO_ROOT / "data" / "reference" / "cath_rsa_reference_20aa.csv"),
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertIn("PASS", res_rsa.stdout)

    def test_verify_paper_results_script(self) -> None:
        res = subprocess.run(
            [sys.executable, str(REPO_ROOT / "scripts" / "verify_paper_results.py")],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertIn("ALL PAPER RESULTS VERIFIED SUCCESSFULLY", res.stdout)


if __name__ == "__main__":
    unittest.main()
