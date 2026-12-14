"""Verify main-text and Supporting Information results directly from data/ CSV and JSON files."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"

MODEL_ORDER = [
    "ESM-2 (650M)",
    "GEMME",
    "StructureDCA",
    "ESM-IF1",
    "ProteinMPNN",
    "Pythia",
    "ProSST-2048",
    "S3F",
]


def main() -> None:
    print("=== 1. Zero-Burial Reference & Shared Compositional Bias (Fig. 1, Fig. S3, Table S3, Table S6) ===")
    meta = json.loads((DATA_DIR / "reference" / "cath_reference_metadata.json").read_text(encoding="utf-8"))["cath_v4_3_s40"]
    assert meta["n_domains_ca"] == 32757 and meta["total_residues_ca"] == 5170775
    assert meta["n_domains_rsa"] == 32755 and meta["total_residues_rsa"] == 5080472
    assert meta["n_mmseqs30_clusters"] == 24391

    s3 = pd.read_csv(DATA_DIR / "reference" / "reference_distributions_20aa.csv").set_index("aa")
    s3_no_c = s3.dropna(subset=["Tsuboyama_offset_neg_ln"])
    r_tsu = float(np.corrcoef(s3_no_c["centered_neg_ln_P0"], s3_no_c["Tsuboyama_offset_neg_ln"])[0, 1])
    assert np.isclose(r_tsu, 0.953, atol=1e-3)

    bias_audit = pd.read_csv(DATA_DIR / "bias" / "megascale238_bias_audit.csv")
    bias_ctl = json.loads((DATA_DIR / "bias" / "megascale238_bias_controls.json").read_text(encoding="utf-8"))
    raw_b = bias_audit[bias_audit["regime"] == "raw"]
    zb_b = bias_audit[bias_audit["regime"] == "zero_burial"]
    med_pair_r = float(bias_ctl["whole_protein_residual_pairwise"]["median"])
    rms_raw = float(raw_b["rms_mt_bias"].mean())
    rms_zb = float(zb_b["rms_mt_bias"].mean())
    assert np.isclose(med_pair_r, 0.891, atol=1e-3)
    assert np.isclose(raw_b["pearson_vs_neg_lnP0"].min(), 0.825, atol=1e-3)
    assert np.isclose(raw_b["pearson_vs_neg_lnP0"].max(), 0.959, atol=1e-3)
    assert np.isclose(rms_raw, 0.349, atol=1e-3) and np.isclose(rms_zb, 0.158, atol=1e-3)

    alpha_sw = pd.read_csv(DATA_DIR / "bias" / "megascale238_alpha_sweep.csv")
    g_rms = alpha_sw.groupby("alpha")["rms_20aa"].mean()
    assert np.isclose(g_rms.loc[1.0], rms_zb, atol=1e-5)
    assert np.isclose(g_rms.min(), 0.154, atol=1e-3) and np.isclose(g_rms.idxmin(), 0.85, atol=1e-6)
    print(
        f"CATH v4.3 ({meta['n_domains_ca']:,} domains, {meta['total_residues_ca']:,} residues): "
        f"Tsuboyama 19-AA r = {r_tsu:.3f}; 8-model pairwise median r = {med_pair_r:.3f}; "
        f"mean RMS {rms_raw:.3f} -> {rms_zb:.3f} ({100.0 * (1.0 - rms_zb / rms_raw):.1f}% reduction)."
    )

    print("\n=== 2. Stability Ranking, Screening & Supervised Baselines (Fig. 2, Fig. 3, Fig. S1, Table S4) ===")
    s4 = pd.read_csv(DATA_DIR / "stability" / "multimetric_stability_summary.csv")
    expected_means = {
        "MegaScale_238": (0.575, 0.666, 0.580, 0.666, 0.775, 0.809, 44.9, 50.0),
        "FireProt_HF": (0.438, 0.502, 0.441, 0.515, 0.672, 0.701, 49.1, 53.2),
        "ThermoMutDB2_HF": (0.369, 0.414, 0.309, 0.361, 0.662, 0.684, 56.9, 60.3),
    }
    for bench, exp in expected_means.items():
        sub = s4[(s4["benchmark"] == bench) & (s4["category"] == "Self-supervised")]
        assert len(sub) == 8 and (sub["ci95_low"] > 0).all()
        vals = (
            sub["spearman_raw"].mean(),
            sub["spearman_zb"].mean(),
            sub["pearson_raw"].mean(),
            sub["pearson_zb"].mean(),
            sub["auroc_raw"].mean(),
            sub["auroc_zb"].mean(),
            sub["hit10_pct_raw"].mean(),
            sub["hit10_pct_zb"].mean(),
        )
        for v, e, tol in zip(vals, exp, (1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 0.1, 0.1)):
            assert np.isclose(v, e, atol=tol), f"{bench}: {v} != {e}"
        print(
            f"{bench:<16} Spearman {vals[0]:.3f} -> {vals[1]:.3f} | "
            f"Pearson {vals[2]:.3f} -> {vals[3]:.3f} | "
            f"AUROC {vals[4]:.3f} -> {vals[5]:.3f} | "
            f"Hit@10% {vals[6]:.1f}% -> {vals[7]:.1f}% (8/8 CI > 0)"
        )

    ms_sum = pd.read_csv(DATA_DIR / "stability" / "megascale238_cluster_summary.csv")
    ms_cl = pd.read_csv(DATA_DIR / "stability" / "megascale238_cluster_deltas.csv")
    for subset, exp_gain in (("single", 0.095), ("multi", 0.157)):
        r0 = ms_sum[(ms_sum["subset"] == subset) & (ms_sum["regime_label"] == "Raw")].set_index("model")["spearman"]
        r1 = ms_sum[(ms_sum["subset"] == subset) & (ms_sum["regime_label"] == "Zero-burial")].set_index("model")["spearman"]
        assert np.isclose((r1 - r0).mean(), exp_gain, atol=1e-3)
    for subset, exp_pos, exp_tot in (("all", 149, 154), ("single", 154, 154), ("multi", 97, 104)):
        vals = ms_cl[ms_cl["subset"] == subset]["delta_sp"].dropna()
        assert len(vals) == exp_tot and int((vals > 0).sum()) == exp_pos

    wp = pd.read_csv(DATA_DIR / "stability" / "within_protein_external.csv")
    for bench, exp0, exp1 in (("FireProt_HF", 0.334, 0.385), ("ThermoMutDB2_HF", 0.265, 0.289)):
        sub = wp[wp["benchmark"] == bench]
        assert len(sub) == 8 and (sub["delta"] > 0).all()
        assert np.isclose(sub["within_protein_spearman_raw"].mean(), exp0, atol=1e-3)
        assert np.isclose(sub["within_protein_spearman_zb"].mean(), exp1, atol=1e-3)

    lt30 = pd.read_csv(DATA_DIR / "stability" / "low_homology_lt30_cath.csv")
    assert (lt30["gain"] > 0).all()
    print("MegaScale clusters (149/154 All, 154/154 Single, 97/104 Multi), within-protein (8/8), and <30% CATH (24/24): PASS.")

    print("\n=== 3. Alternative References & Geometric Sensitivity (Fig. 4, Table S5, Table S6) ===")
    corr4a = pd.read_csv(DATA_DIR / "reference" / "reference_pairwise_correlations.csv", index_col=0)
    assert np.isclose(corr4a.loc["Zero-burial", "Surface (RSA>=0.5)"], 0.939, atol=1e-3)
    assert np.isclose(corr4a.loc["Zero-burial", "Global freq."], 0.713, atol=1e-3)
    assert np.isclose(corr4a.loc["Zero-burial", "MobiDB"], 0.708, atol=1e-3)

    f4c = pd.read_csv(DATA_DIR / "stability" / "reference_cross_model_gains.csv")
    diff_sf = f4c["d_zero_burial"] - f4c["d_surface_rsa05"]
    assert (diff_sf > 0).all() and np.isclose(diff_sf.min(), 0.009, atol=1e-3) and np.isclose(diff_sf.max(), 0.019, atol=1e-3)

    t5 = pd.read_csv(DATA_DIR / "stability" / "megascale238_weight_optimization.csv")
    t5_m = t5.groupby("reference")[["sp_alpha1", "sp_alpha_star"]].mean()
    assert np.isclose(t5_m.loc["Zero-burial", "sp_alpha1"], 0.666, atol=1e-3)
    assert np.isclose(t5_m.loc["Zero-burial", "sp_alpha_star"], 0.673, atol=1e-3)
    assert np.isclose(t5_m.loc["CATH RSA>=0.5", "sp_alpha1"], 0.650, atol=1e-3)
    assert np.isclose(t5_m.loc["CATH RSA>=0.5", "sp_alpha_star"], 0.658, atol=1e-3)

    oat = pd.read_csv(DATA_DIR / "reference" / "oat_geometric_sensitivity.csv")
    assert len(oat) == 24
    print(f"Alternative references (Zero-burial > Surface in 8/8 models, +{diff_sf.min():.3f} to +{diff_sf.max():.3f}) & 24 OAT settings: PASS.")

    print("\n=== 4. ProteinGym Phenotype Dependence (Fig. 5, Fig. S2A, Fig. S4, Table S7) ===")
    pg = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym217_summary.csv")
    pg_raw = pg[pg["regime"] == "Raw"]
    pg_zb = pg[pg["regime"] == "Zero-burial"]
    assert np.isclose(pg_raw["Function_Stability"].mean(), 0.590, atol=1e-3)
    assert np.isclose(pg_zb["Function_Stability"].mean(), 0.674, atol=1e-3)
    assert np.isclose(pg_raw["Function_Binding"].mean(), 0.379, atol=1e-3)
    assert np.isclose(pg_zb["Function_Binding"].mean(), 0.325, atol=1e-3)
    assert np.isclose(pg_raw["Depth_2"].mean(), 0.322, atol=1e-3)
    assert np.isclose(pg_zb["Depth_2"].mean(), 0.464, atol=1e-3)

    pg_rsa = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym217_rsa_stratified.csv")
    dcol = [c for c in pg_rsa.columns if "delta" in c.lower()][0]
    rsa_m = pg_rsa.groupby(["selection_type", "rsa_bin"])[dcol].mean()
    k_surf = [k for k in pg_rsa["rsa_bin"].unique() if "surf" in k.lower()][0]
    assert np.isclose(rsa_m.loc[("Stability", k_surf)], 0.064, atol=1e-3)
    assert np.isclose(rsa_m.loc[("Binding", k_surf)], -0.081, atol=1e-3)
    assert np.isclose(rsa_m.loc[("Expression", k_surf)], -0.072, atol=1e-3)
    assert np.isclose(rsa_m.loc[("Activity", k_surf)], -0.044, atol=1e-3)

    pg30 = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym_stability_30models.csv")
    assert len(pg30) == 30 and (pg30["ci95_lo"] > 0).all()

    b13 = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym_binding_13assays.csv")
    b_means = b13.groupby("DMS_id")["delta_all_zb_minus_raw"].mean()
    assert len(b_means) == 13 and int((b_means > 0).sum()) == 5 and int((b_means < 0).sum()) == 8
    print("ProteinGym 217 (Stability 0.590->0.674, Binding 0.379->0.325, D2 0.322->0.464, 30/30 Stability models): PASS.")

    print("\n=== 5. Supervised Stability Training Alignment (Fig. 6, Fig. S2B) ===")
    fp24 = pd.read_csv(DATA_DIR / "stability" / "fireprot_hf_24models.csv")
    assert len(fp24) == 24
    ss16 = fp24[fp24["category"] == "Self-supervised"]
    assert len(ss16) == 16 and (ss16["diff_pooled"] > 0).all()

    sup_sum = pd.read_csv(DATA_DIR / "supervised" / "supervised_shift_summary.csv")
    sup_vec = pd.read_csv(DATA_DIR / "supervised" / "supervised_shift_20aa.csv")
    r_mpnn = float(np.corrcoef(sup_vec["neg_ln_p0_centered"], sup_vec["thermompnn_shift_hf411"])[0, 1])
    r_dpo = float(np.corrcoef(sup_vec["neg_ln_p0_centered"], sup_vec["proteindpo_shift_hf411"])[0, 1])
    assert np.isclose(r_mpnn, 0.963, atol=1e-3) and np.isclose(r_dpo, 0.942, atol=1e-3)
    assert int(sup_sum["n_chains_411"].iloc[0]) == 411 and int(sup_sum["n_muts_411"].iloc[0]) == 1622638
    print(
        f"FireProt (HF) 16/16 self-supervised positive; ThermoMutDB 2.0 (HF) 411-chain shifts: "
        f"ThermoMPNN r = {r_mpnn:.3f} (R^2 = {r_mpnn**2*100:.1f}%), "
        f"ProteinDPO r = {r_dpo:.3f} (R^2 = {r_dpo**2*100:.1f}%)."
    )

    print("\nALL PAPER RESULTS VERIFIED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
