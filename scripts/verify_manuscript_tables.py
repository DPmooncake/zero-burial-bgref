"""Verify all main-text and supplementary benchmark metrics directly from data/ CSV tables."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"

MODEL_ORDER = [
    "esm2_650m",
    "gemme",
    "structuredca",
    "esm_if1",
    "proteinmpnn",
    "pythia",
    "prosst_2048",
    "s3f",
]


def main() -> None:
    print("=== 1. MegaScale 238 & MegaScale-D (Table S3a, Fig. 2, Fig. S2) ===")
    ms_ci = pd.read_csv(DATA_DIR / "04_reference_state_comparisons" / "megascale238_all_references_ci_8models.csv")
    ms_matched = pd.read_csv(DATA_DIR / "02_megascale_stability_and_epistasis" / "megascale238_matched_single_vs_multi_104clusters.csv")
    ms_epi = pd.read_csv(DATA_DIR / "02_megascale_stability_and_epistasis" / "megascale_d_double_mutant_epistasis_6models.csv")
    print(f"{'Model':<14} {'All Raw->ZB':>15} {'All d [95% CI]':>24} {'Multi d [95% CI]':>24} {'vs MobiDB [95% CI]':>24}")
    for mk in MODEL_ORDER:
        r_all = ms_ci[(ms_ci["model_key"] == mk) & (ms_ci["subset"] == "all") & (ms_ci["comparison"] == "zero_burial_vs_raw")].iloc[0]
        r_mul = ms_ci[(ms_ci["model_key"] == mk) & (ms_ci["subset"] == "multi") & (ms_ci["comparison"] == "zero_burial_vs_raw")].iloc[0]
        r_mob = ms_ci[(ms_ci["model_key"] == mk) & (ms_ci["subset"] == "all") & (ms_ci["comparison"] == "zero_burial_vs_mobidb")].iloc[0]
        assert r_all["ci95_lo"] > 0 and r_mul["ci95_lo"] > 0 and r_mob["ci95_lo"] > 0
        print(
            f"{r_all['model']:<14} {r_all['spearman_b']:.3f} -> {r_all['spearman_a']:.3f}  "
            f"{r_all['diff']:+.3f} [{r_all['ci95_lo']:+.3f},{r_all['ci95_hi']:+.3f}]  "
            f"{r_mul['diff']:+.3f} [{r_mul['ci95_lo']:+.3f},{r_mul['ci95_hi']:+.3f}]  "
            f"{r_mob['diff']:+.3f} [{r_mob['ci95_lo']:+.3f},{r_mob['ci95_hi']:+.3f}]"
        )
    assert (ms_matched["ci95_lo"] > 0).all()
    print(f"Matched-domain Multi > Single (131 domains / 104 clusters): 8/8 > 0 ({ms_matched['multi_minus_single'].min():+.3f} to {ms_matched['multi_minus_single'].max():+.3f})")

    # MegaScale-D epistasis exact algebraic invariance
    for mdl in ("ESM-IF1", "ProteinMPNN", "S3F"):
        e_raw = ms_epi[(ms_epi["model"] == mdl) & (ms_epi["regime"] == "raw")].iloc[0]
        e_zb = ms_epi[(ms_epi["model"] == mdl) & (ms_epi["regime"] == "zero_burial")].iloc[0]
        assert np.isclose(e_raw["epi_153"], e_zb["epi_153"], atol=1e-9)
        assert np.isclose(e_raw["spec_epi_132"], e_zb["spec_epi_132"], atol=1e-9)
    print("MegaScale-D pairwise epistasis invariance (total & specific): verified exact (delta = 0.000).")

    print("\n=== 2. External Crystal (S669, PTMUL) & <30% CATH Low-Homology (Table S3b, Fig. 3, Fig. S3) ===")
    ext = pd.read_csv(DATA_DIR / "03_external_crystal_and_engineering" / "external_s669_ptmul_summary_8models.csv")
    pdb_boot = pd.read_csv(DATA_DIR / "03_external_crystal_and_engineering" / "external_s669_ptmul_pdb_bootstrap_8models.csv")
    ms30 = pd.read_csv(DATA_DIR / "02_megascale_stability_and_epistasis" / "megascale_lt30_cath_8models.csv")
    lopo = pd.read_csv(DATA_DIR / "03_external_crystal_and_engineering" / "s669_lt30_lopo_8models.csv")
    print(f"{'Model':<14} {'S669 Raw->ZB':>15} {'PTMUL Raw->ZB':>15} {'S669 <30% d':>13} {'MS <30% d':>12}")
    for mk in MODEL_ORDER:
        s_f = ext[(ext["model_key"] == mk) & (ext["subset"] == "S669_full")].iloc[0]
        s_l = ext[(ext["model_key"] == mk) & (ext["subset"] == "S669_lt30_cath")].iloc[0]
        p_f = ext[(ext["model_key"] == mk) & (ext["subset"] == "PTMUL_full")].iloc[0]
        m30 = ms30[ms30["model"] == s_f["model"]].iloc[0]
        assert s_f["zb_vs_raw_lo"] > 0 and s_l["zb_vs_raw_lo"] > 0 and p_f["zb_vs_raw_lo"] > 0 and m30["all_ci_lo"] > 0
        print(
            f"{s_f['model']:<14} {s_f['raw']:.3f} -> {s_f['zero_burial']:.3f}  "
            f"{p_f['raw']:.3f} -> {p_f['zero_burial']:.3f}  "
            f"{s_l['zb_vs_raw_diff']:+11.3f}  "
            f"{m30['all_delta']:+10.3f}"
        )
    s669_f_pdb = pdb_boot[pdb_boot["subset"] == "S669_full"]
    ptmul_f_pdb = pdb_boot[pdb_boot["subset"] == "PTMUL_full"]
    s669_30_pdb = pdb_boot[pdb_boot["subset"] == "S669_lt30_cath"]
    assert int((s669_f_pdb["pdb_boot_lo"] > 0).sum()) == 7
    assert int((ptmul_f_pdb["pdb_boot_lo"] > 0).sum()) == 5
    assert int((ptmul_f_pdb["macro_boot_lo"] > 0).sum()) == 5
    assert int((s669_30_pdb["pdb_boot_lo"] > 0).sum()) == 4
    assert int((s669_30_pdb["macro_boot_lo"] > 0).sum()) == 7
    assert (lopo["n_pos_of_12"] == 12).all()
    print(
        "PDB-level paired bootstrap > 0: S669 full pooled 7/8, PTMUL full pooled 5/8, PTMUL macro 5/8, "
        "S669 <30% pooled 4/8, S669 <30% macro 7/8; LOPO 12/12 positive for all 8 models."
    )

    scr = pd.read_csv(DATA_DIR / "03_external_crystal_and_engineering" / "stabilizing_screening_curves_8models.csv")
    scr_m = scr.groupby(["benchmark", "top_label", "regime"])["hit_rate"].mean()
    assert np.isclose(scr_m.loc[("MegaScale238", "Top 5%", "raw")], 0.5212, atol=1e-3)
    assert np.isclose(scr_m.loc[("MegaScale238", "Top 5%", "zero_burial")], 0.5877, atol=1e-3)
    assert np.isclose(scr_m.loc[("S669_PTMUL", "Top 5%", "raw")], 0.5633, atol=1e-3)
    assert np.isclose(scr_m.loc[("S669_PTMUL", "Top 5%", "zero_burial")], 0.6377, atol=1e-3)
    print(
        f"Stabilizing Top-5% hit rate (Fig. 3B): MegaScale238 "
        f"{scr_m.loc[('MegaScale238', 'Top 5%', 'raw')]*100:.1f}% -> {scr_m.loc[('MegaScale238', 'Top 5%', 'zero_burial')]*100:.1f}%, "
        f"S669+PTMUL {scr_m.loc[('S669_PTMUL', 'Top 5%', 'raw')]*100:.1f}% -> {scr_m.loc[('S669_PTMUL', 'Top 5%', 'zero_burial')]*100:.1f}%."
    )

    print("\n=== 3. ProteinGym 217, Surface Sign Reversal & 95-Model Audit (Table S4, Fig. 5, Fig. S1A) ===")
    pg = pd.read_csv(DATA_DIR / "05_proteingym_phenotype_divergence" / "proteingym_217_official_summary_8models.csv")
    pg_b = pd.read_csv(DATA_DIR / "05_proteingym_phenotype_divergence" / "proteingym_217_paired_bootstrap_8models.csv")
    pg30 = pd.read_csv(DATA_DIR / "05_proteingym_phenotype_divergence" / "proteingym_30families_stability_ci.csv")
    pg95 = pd.read_csv(DATA_DIR / "05_proteingym_phenotype_divergence" / "proteingym_95models_scale_audit.csv")
    print(f"{'Model':<14} {'Stab Raw->ZB':>15} {'Bind Raw->ZB':>15} {'D2 Raw->ZB':>15} {'Stab 95% CI (Wins)':>28}")
    for mk in MODEL_ORDER:
        r0 = pg[(pg["model_key"] == mk) & (pg["regime"] == "Raw")].iloc[0]
        r1 = pg[(pg["model_key"] == mk) & (pg["regime"] == "Zero-burial")].iloc[0]
        b = pg_b[(pg_b["model_key"] == mk) & (pg_b["comparison"] == "ZeroBurial_minus_Raw")].iloc[0]
        assert b["stab_ci95_lo"] > 0 and r1["Function_Binding"] < r0["Function_Binding"]
        print(
            f"{r0['model']:<14} {r0['Function_Stability']:.3f} -> {r1['Function_Stability']:.3f}  "
            f"{r0['Function_Binding']:.3f} -> {r1['Function_Binding']:.3f}  "
            f"{r0['Depth_2']:.3f} -> {r1['Depth_2']:.3f}  "
            f"{b['stab_diff']:+.3f} [{b['stab_ci95_lo']:+.3f},{b['stab_ci95_hi']:+.3f}] ({int(b['stab_wins_of_66'])}/66)"
        )
    pg_exp = pd.read_csv(DATA_DIR / "05_proteingym_phenotype_divergence" / "proteingym_217_experimental_rsa_20aa_pref.csv")
    exp_corrs = {}
    for (st, rb), sub in pg_exp.groupby(["selection_type", "rsa_bin"]):
        exp_corrs[(st, rb)] = float(np.corrcoef(sub["neg_ln_p0"], sub["exp_pref"])[0, 1])
    assert np.isclose(exp_corrs[("Stability", "Core_lt_0.2")], 0.832, atol=2e-3)
    assert np.isclose(exp_corrs[("Stability", "Surface_ge_0.5")], 0.446, atol=2e-3)
    assert np.isclose(exp_corrs[("Expression", "Surface_ge_0.5")], -0.541, atol=2e-3)
    assert np.isclose(exp_corrs[("Binding", "Core_lt_0.2")], 0.482, atol=2e-3)
    assert np.isclose(exp_corrs[("Binding", "Surface_ge_0.5")], -0.657, atol=2e-3)
    print(
        f"Model-independent experimental 20-AA preference r vs -ln P0 (Core -> Surface, Fig. 5C-D / Table S4): "
        f"Stability {exp_corrs[('Stability', 'Core_lt_0.2')]:+.3f} -> {exp_corrs[('Stability', 'Surface_ge_0.5')]:+.3f}, "
        f"Expression {exp_corrs[('Expression', 'Core_lt_0.2')]:+.3f} -> {exp_corrs[('Expression', 'Surface_ge_0.5')]:+.3f}, "
        f"Binding {exp_corrs[('Binding', 'Core_lt_0.2')]:+.3f} -> {exp_corrs[('Binding', 'Surface_ge_0.5')]:+.3f}."
    )

    assert len(pg30) == 30 and (pg30["ci95_lo"] > 0).all()
    # Cross-table parity check: ProSST-2048 matches ProteinGym official scores across Table S4, Fig. S1A, and 95-model audit
    p30 = pg30[pg30["model_key"] == "ProSST-2048"].iloc[0]
    pb = pg_b[(pg_b["model_key"] == "prosst_2048") & (pg_b["comparison"] == "ZeroBurial_minus_Raw")].iloc[0]
    assert np.isclose(p30["delta_sp"], pb["stab_diff"], atol=1e-6)
    off = pg95[~pg95["is_restored_ref"]]
    nat = off[off["scale_regime"] == "Native nat-scale"]
    comp = off[off["scale_regime"] == "Compressed / length-averaged"]
    zsc = off[off["scale_regime"] == "Z-scored hybrid ensemble"]
    assert len(off) == 95 and len(nat) == 59 and len(comp) == 33 and len(zsc) == 3
    assert (nat["d_stab"] > 0).all()
    print(
        f"Extended ProteinGym Stability: 30/30 families CI > 0; 95 official models = "
        f"59 un-averaged natural-log (59/59 positive, median {nat['d_stab'].median():+.3f}) "
        f"+ 33 length-averaged/compressed + 3 z-scored hybrid ensembles."
    )

    print("\n=== 4. Reference Ablation (Table S5a) & Scale-Matched Negative Controls (Table S5b) ===")
    ab = pd.read_csv(DATA_DIR / "04_reference_state_comparisons" / "megascale238_ref_ablation_alpha_tuned_8models.csv")
    bg_only = pd.read_csv(DATA_DIR / "04_reference_state_comparisons" / "megascale238_background_only_baseline.csv").set_index("subset")
    assert np.isclose(bg_only.loc["All", "background_only_spearman"], 0.290, atol=1e-3)
    zb_a1 = ab[ab["reference"] == "Zero-burial"]["sp_alpha1"].mean()
    zb_opt = ab[ab["reference"] == "Zero-burial"]["sp_alpha_star"].mean()
    mpnn_sub = ab[ab["reference"] == "ProteinMPNN L=1"].set_index("model")
    zb_sub = ab[ab["reference"] == "Zero-burial"].set_index("model")
    mpnn_lead = zb_sub["sp_alpha1"] - mpnn_sub["sp_alpha1"]
    assert np.isclose(mpnn_sub["sp_alpha1"].mean(), 0.6324, atol=1e-3)
    assert np.isclose(mpnn_lead.min(), 0.0206, atol=1e-3) and np.isclose(mpnn_lead.max(), 0.0466, atol=1e-3)
    for ref_name in ("CATH RSA>=0.5", "CATH RSA>=0.7", "CATH RSA>=0.8", "Global freq.", "MobiDB", "ProteinMPNN L=1", "Rose burial (std-matched)"):
        sub = ab[ab["reference"] == ref_name]
        assert len(sub) == 8 and (sub["zb_minus_ref_a1_lo"] > 0).all() and (sub["zb_minus_ref_opt_lo"] > 0).all()
    print(
        f"MegaScale 238 reference ablation: Zero-burial mean rho={zb_a1:.3f} (alpha=1.0) / {zb_opt:.3f} (oracle alpha*), "
        f"Background-only={bg_only.loc['All', 'background_only_spearman']:.3f}, "
        f"lead over official ProteinMPNN L=1={mpnn_lead.min():+.3f}..{mpnn_lead.max():+.3f} (8/8 CI > 0)."
    )

    ms115 = pd.read_csv(DATA_DIR / "01_background_bias_audit" / "megascale115_23models_unsupervised_vs_supervised.csv")
    lam = pd.read_csv(DATA_DIR / "01_background_bias_audit" / "megascale115_scale_matched_lambda_23models.csv")
    unsup = ms115[ms115["category"] == "Unsupervised"]
    sup = ms115[ms115["category"] == "Supervised"]
    biop = ms115[ms115["category"] == "Untrained biophysical"]
    assert len(unsup) == 15 and (unsup["delta_sp"] > 0).all()
    assert len(sup) == 6 and (sup["delta_sp"] < 0).all()
    assert len(biop) == 2 and (biop["delta_sp"] < 0).all()
    lam_u = lam[lam["category"] == "Unsupervised"]
    lam_s = lam[lam["category"] == "Supervised"]
    lam_b = lam[lam["category"] == "Untrained biophysical"]
    assert len(lam_u) == 15 and len(lam_s) == 6 and len(lam_b) == 2
    assert (lam_u["d_lam_p02"] > 0.04).all() and (lam_s["best_delta"] < 0.01).all() and (lam_b["best_delta"] < 0.015).all()
    print(
        f"MegaScale 115 (23 models): 15/15 unsupervised positive, 6/6 supervised & 2/2 untrained biophysical negative at alpha=1.0; "
        f"scale-matched peak delta: unsupervised {lam_u['best_delta'].min():+.3f}..{lam_u['best_delta'].max():+.3f} "
        f"vs supervised {lam_s['best_delta'].min():+.3f}..{lam_s['best_delta'].max():+.3f} "
        f"and untrained biophysical {lam_b['best_delta'].min():+.3f}..{lam_b['best_delta'].max():+.3f}."
    )

    print("\nALL MANUSCRIPT BENCHMARK CHECKS PASSED.")


if __name__ == "__main__":
    main()
