"""Verify main-text and Supporting Information results directly from data/ CSV and JSON files."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

if __package__:
    from .reproduce_1o6x_screening import reproduce as reproduce_1o6x
    from .summarize_scale_matched import summarize
else:
    from reproduce_1o6x_screening import reproduce as reproduce_1o6x
    from summarize_scale_matched import summarize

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


def check_stability(s4):
    data = DATA_DIR / "stability"
    fig = pd.read_csv(data / "external_supervised_comparison.csv")
    ext = s4[s4.benchmark != "MegaScale_238"]
    if len(fig) != 24 or len(ext) != 24 or len(s4) != 32:
        raise ValueError("External benchmark model counts")
    table = ext.set_index(["benchmark", "model"], verify_integrity=True).sort_index()
    panel = fig.set_index(["dataset", "model_label"], verify_integrity=True).sort_index()
    if list(table.index) != list(panel.index) or not np.array_equal(table.category, panel.category):
        raise ValueError("External benchmark model labels")
    np.testing.assert_allclose(panel[["raw_spearman", "zero_burial_spearman", "gain"]],
                               table[["spearman_raw", "spearman_zb", "delta_spearman"]], atol=1e-7)
    names = ["SPURS", "ThermoMPNN", "ProteinDPO", "Stability Oracle"]
    for bench, expected in [
        ("FireProt_HF", [.665233, .648825, .597824, .624306]),
        ("ThermoMutDB2_HF", [.550998, .549231, .523482, .501981]),
    ]:
        np.testing.assert_allclose(table.loc[bench].loc[names, "spearman_raw"], expected, atol=1e-6)
    splits = pd.read_csv(data / "spurs_tmdb2_splits.csv").set_index("split", verify_integrity=True)
    splits = splits.sort_index()
    if list(splits.index) != ["multi_ddg", "multi_dtm", "single_ddg", "single_dtm"]:
        raise ValueError("SPURS split labels")
    np.testing.assert_array_equal(splits.model_key, ["spurs_multi"] * 2 + ["spurs"] * 2)
    np.testing.assert_array_equal(splits.n, [834, 570, 3828, 2937])
    manifest = pd.read_csv(REPO_ROOT / "splits" / "tmdb2_hf411_chains.csv")
    counts = manifest[["n_" + name for name in splits.index]]
    if len(manifest) != 411 or manifest.duplicated(["pdb_code", "chain"]).any():
        raise ValueError("Invalid ThermoMutDB 2.0 (HF) chain manifest")
    np.testing.assert_array_equal(counts.sum(axis=1), manifest.n_variants_total)
    np.testing.assert_array_equal(counts.sum(axis=0), splits.n)
    rho = np.average(splits.spearman, weights=splits.n)
    np.testing.assert_allclose(rho, table.loc[("ThermoMutDB2_HF", "SPURS"), "spearman_raw"], atol=1e-12)
    curves = pd.read_csv(data / "stabilizing_screening_curves.csv")
    curves["benchmark"] = curves.benchmark.replace({"MegaScale238": "MegaScale_238"})
    rates = curves.pivot(index=["benchmark", "top_frac"], columns="regime", values="mean_hit_rate")
    if len(rates) != 15 or not curves.n_models.eq(8).all() or not (rates.zero_burial > rates.raw).all():
        raise ValueError("Figure 6A screening curves")
    means = s4[s4.category == "Self-supervised"].groupby("benchmark").mean(numeric_only=True)
    np.testing.assert_allclose(100 * rates.xs(.1, level=1)[["raw", "zero_burial"]],
                               means[["hit10_pct_raw", "hit10_pct_zb"]], atol=1e-6)
    refs = pd.read_csv(data / "reference_benchmarks_comparison.csv").set_index("benchmark_key")
    keys = ["FireProt_HF", "MegaScale_All", "ThermoMutDB2_HF_w4"]
    np.testing.assert_allclose(refs.loc[keys, ["raw", "zero_burial"]],
                               means[["spearman_raw", "spearman_zb"]], atol=1e-6)
    rsa = pd.read_csv(data / "megascale238_burial_stratified.csv")
    strata = rsa.groupby(["burial_bin", "regime"]).spearman.mean().unstack()
    np.testing.assert_allclose(strata[["raw", "zero_burial"]],
                               [[.546, .658], [.455, .588], [.364, .449]], atol=.00051)
    print(f"Figure 2D SPURS = {rho:.6f} across {splits.n.sum()} records.")


def check_s8(fp24):
    directory = DATA_DIR / "stability"
    sweep = pd.read_csv(directory / "fireprot_hf_scale_matched_24models.csv")
    expected = pd.read_csv(directory / "fireprot_hf_scale_matched_summary.csv")
    actual = summarize(sweep)
    pd.testing.assert_frame_equal(actual, expected, rtol=1e-10, atol=1e-12)
    native = fp24.set_index("model_key").rename(index={"s3f_fusion": "s3f"}).sort_index()
    baseline = sweep[sweep.lambda_sd == 0].set_index("model").sort_index()
    np.testing.assert_array_equal(native.index, baseline.index)
    np.testing.assert_array_equal(native.category, baseline.group)
    np.testing.assert_allclose(native[["raw_pooled_sp", "diff_pooled"]],
                               baseline[["raw", "native_delta"]], atol=1e-8)
    best = actual[actual.statistic == "model_specific_maximum"]
    np.testing.assert_allclose(best.mean_delta_rho, [.084, .003, .006], atol=.00051)
    print("Table S8: all 126 summaries rebuilt from 24 methods x 41 strengths.")


def check_1o6x():
    composition, hits, selected, curves = reproduce_1o6x()
    np.testing.assert_array_equal(hits.candidates, [50] * 6)
    np.testing.assert_array_equal(hits.hits, [29, 37, 31, 45, 31, 41])
    np.testing.assert_array_equal(hits.experimental_top50, [6, 13, 7, 18, 6, 13])

    # Figure 6B pools three equal-sized lists per regime and one experimental list.
    counts = composition.set_index("mutant_aa").loc[list("ARNDCQEGHILKMFPSTWYV")]
    np.testing.assert_allclose(counts[["raw", "ZB", "experimental"]].to_numpy().T
                               * np.array([1.5, 1.5, 0.5])[:, None], [
        [14, 13, 3, 8, 0, 16, 20, 2, 2, 5, 14, 18, 4, 3, 4, 8, 6, 0, 2, 8],
        [12, 9, 0, 1, 9, 27, 5, 1, 4, 7, 15, 7, 12, 8, 3, 1, 3, 12, 9, 5],
        [2, 4, 0, 0, 6, 1, 0, 0, 1, 4, 6, 2, 4, 4, 0, 0, 0, 6, 6, 4],
    ])
    wc = selected[selected.mutation.str[-1].isin(["W", "C"])]
    np.testing.assert_array_equal(wc.groupby("model").size().loc[["ESM-IF1", "ProteinMPNN", "Pythia"]],
                                  [5, 10, 6])
    if not (wc.regime.eq("ZB").all() and wc.stabilizing.all()):
        raise ValueError("Unexpected W/C selections in Figure 6B")

    # Figure 6C counts stabilizing variants at the strict zero threshold.
    key = ["model", "regime"]
    at_zero = curves.loc[curves.ddG < 0].groupby(key).cumulative_count.max()
    np.testing.assert_array_equal(at_zero, hits.set_index(key).hits.sort_index())
    mpnn = selected[selected.model == "ProteinMPNN"]
    initial = mpnn.loc[mpnn.regime == "raw", "mutation"]
    entered = mpnn[mpnn.regime.eq("ZB") & ~mpnn.mutation.isin(initial)]
    if len(entered) != 30 or entered.stabilizing.sum() != 29:
        raise ValueError("ProteinMPNN turnover differs from Section 3.6")
    print("1O6X (1,356 single mutants, hits per 50: 29->37, 31->45, 31->41): PASS.")


def main() -> None:
    print("=== 1. Zero-Burial Reference & Shared Compositional Bias (Fig. 1, Fig. S3, Table S3, Table S6) ===")
    meta = json.loads((DATA_DIR / "reference" / "cath_reference_metadata.json").read_text(encoding="utf-8"))["cath_v4_3_s40"]
    if not (meta['n_domains_ca'] == 32757 and meta['total_residues_ca'] == 5170775):
        raise ValueError("Check failed: meta['n_domains_ca'] == 32757 and meta['total_residues_ca'] == 5170775")
    if not (meta['n_domains_rsa'] == 32755 and meta['total_residues_rsa'] == 5080472):
        raise ValueError("Check failed: meta['n_domains_rsa'] == 32755 and meta['total_residues_rsa'] == 5080472")

    s3 = pd.read_csv(DATA_DIR / "reference" / "reference_distributions_20aa.csv").set_index("aa")
    s3_no_c = s3.dropna(subset=["Tsuboyama_offset_neg_ln"])
    r_tsu = float(np.corrcoef(s3_no_c["centered_neg_ln_P0"], s3_no_c["Tsuboyama_offset_neg_ln"])[0, 1])
    if not (np.isclose(r_tsu, 0.953, atol=0.001)):
        raise ValueError('Check failed: np.isclose(r_tsu, 0.953, atol=0.001)')

    bias_audit = pd.read_csv(DATA_DIR / "bias" / "megascale238_bias_audit.csv")
    bias_ctl = json.loads((DATA_DIR / "bias" / "megascale238_bias_controls.json").read_text(encoding="utf-8"))
    residuals = pd.read_csv(DATA_DIR / "bias" / "megascale238_20aa_residuals.csv")
    keys = ["model_key", "regime"]
    matrix = residuals.pivot(index=keys, columns="aa", values="mt_bias_z")
    audit = bias_audit.set_index(keys, verify_integrity=True).sort_index()
    if matrix.shape != (40, 20) or matrix.isna().any().any() or list(matrix.index) != list(audit.index):
        raise ValueError("Incomplete Figure 1A residual profiles")
    np.testing.assert_allclose(np.sqrt((matrix**2).mean(axis=1)), audit.rms_mt_bias, atol=1e-9)
    boot = pd.read_csv(DATA_DIR / "bias" / "megascale238_rms_bootstrap.csv")
    boot["regime"] = boot.regime.replace({"zero_burial_glm": "zero_burial"})
    points = boot.set_index(keys, verify_integrity=True)
    np.testing.assert_allclose(points.rms_mt_bias, audit.loc[points.index].rms_mt_bias, atol=1e-9)
    raw_b = bias_audit[bias_audit["regime"] == "raw"]
    zb_b = bias_audit[bias_audit["regime"] == "zero_burial"]
    med_pair_r = float(bias_ctl["whole_protein_residual_pairwise"]["median"])
    rms_raw = float(raw_b["rms_mt_bias"].mean())
    rms_zb = float(zb_b["rms_mt_bias"].mean())
    if not (np.isclose(med_pair_r, 0.891, atol=0.001)):
        raise ValueError('Check failed: np.isclose(med_pair_r, 0.891, atol=0.001)')
    if not (np.isclose(raw_b['pearson_vs_neg_lnP0'].min(), 0.825, atol=0.001)):
        raise ValueError("Check failed: np.isclose(raw_b['pearson_vs_neg_lnP0'].min(), 0.825, atol=0.001)")
    if not (np.isclose(raw_b['pearson_vs_neg_lnP0'].max(), 0.959, atol=0.001)):
        raise ValueError("Check failed: np.isclose(raw_b['pearson_vs_neg_lnP0'].max(), 0.959, atol=0.001)")
    if not (np.isclose(rms_raw, 0.349, atol=0.001) and np.isclose(rms_zb, 0.158, atol=0.001)):
        raise ValueError('Check failed: np.isclose(rms_raw, 0.349, atol=0.001) and np.isclose(rms_zb, 0.158, atol=0.001)')

    alpha_sw = pd.read_csv(DATA_DIR / "bias" / "megascale238_alpha_sweep.csv")
    curves = alpha_sw.pivot(index="alpha", columns="model", values="sp_all")
    np.testing.assert_allclose(curves.index, np.arange(41) / 20, atol=1e-10)
    np.testing.assert_array_equal(curves.columns, sorted(MODEL_ORDER))
    np.testing.assert_allclose(curves.max(), alpha_sw.groupby("model").sp_opt.first(), atol=1e-8)
    g_rms = alpha_sw.groupby("alpha")["rms_20aa"].mean()
    if not (np.isclose(g_rms.loc[1.0], rms_zb, atol=1e-05)):
        raise ValueError('Check failed: np.isclose(g_rms.loc[1.0], rms_zb, atol=1e-05)')
    if not (np.isclose(g_rms.min(), 0.154, atol=0.001) and np.isclose(g_rms.idxmin(), 0.85, atol=1e-06)):
        raise ValueError('Check failed: np.isclose(g_rms.min(), 0.154, atol=0.001) and np.isclose(g_rms.idxmin(), 0.85, atol=1e-06)')
    print(
        f"CATH v4.3 ({meta['n_domains_ca']:,} domains, {meta['total_residues_ca']:,} residues): "
        f"Tsuboyama 19-AA r = {r_tsu:.3f}; 8-model pairwise median r = {med_pair_r:.3f}; "
        f"mean RMS {rms_raw:.3f} -> {rms_zb:.3f} ({100.0 * (1.0 - rms_zb / rms_raw):.1f}% reduction)."
    )

    print("\n=== 2. Stability Ranking, Screening & Supervised Baselines (Fig. 2, Fig. 6A, Fig. S1, Table S4) ===")
    s4 = pd.read_csv(DATA_DIR / "stability" / "multimetric_stability_summary.csv")
    check_stability(s4)
    expected_means = {
        "MegaScale_238": (0.575, 0.666, 0.580, 0.666, 0.767, 0.811, 46.8, 52.4),
        "FireProt_HF": (0.438, 0.502, 0.441, 0.515, 0.672, 0.701, 49.1, 53.2),
        "ThermoMutDB2_HF": (0.369, 0.414, 0.309, 0.361, 0.662, 0.684, 56.9, 60.3),
    }
    for bench, exp in expected_means.items():
        sub = s4[(s4["benchmark"] == bench) & (s4["category"] == "Self-supervised")]
        if not (len(sub) == 8 and (sub['ci95_low'] > 0).all()):
            raise ValueError("Check failed: len(sub) == 8 and (sub['ci95_low'] > 0).all()")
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
            if not (np.isclose(v, e, atol=tol)):
                raise ValueError(f'{bench}: {v} != {e}')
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
        if not (np.isclose((r1 - r0).mean(), exp_gain, atol=0.001)):
            raise ValueError('Check failed: np.isclose((r1 - r0).mean(), exp_gain, atol=0.001)')
    for subset, exp_pos, exp_tot in (("all", 149, 154), ("single", 154, 154), ("multi", 97, 104)):
        vals = ms_cl[ms_cl["subset"] == subset]["delta_sp"].dropna()
        if not (len(vals) == exp_tot and int((vals > 0).sum()) == exp_pos):
            raise ValueError('Check failed: len(vals) == exp_tot and int((vals > 0).sum()) == exp_pos')

    lt30 = pd.read_csv(DATA_DIR / "stability" / "low_homology_lt30_cath.csv")
    if len(lt30) != 24:
        raise ValueError("Expected 24 Figure S1B comparisons")
    if not ((lt30['gain'] > 0).all()):
        raise ValueError("Check failed: (lt30['gain'] > 0).all()")
    print("MegaScale clusters (149/154 All, 154/154 Single, 97/104 Multi), and <30% CATH (24/24): PASS.")

    print("\n=== 3. Alternative References & Geometric Sensitivity (Fig. 3, Table S5, Table S6) ===")
    corr4a = pd.read_csv(DATA_DIR / "reference" / "reference_pairwise_correlations.csv", index_col=0)
    if not (np.isclose(corr4a.loc['Zero-burial', 'Surface (RSA>=0.5)'], 0.939, atol=0.001)):
        raise ValueError("Check failed: np.isclose(corr4a.loc['Zero-burial', 'Surface (RSA>=0.5)'], 0.939, atol=0.001)")
    if not (np.isclose(corr4a.loc['Zero-burial', 'Global freq.'], 0.713, atol=0.001)):
        raise ValueError("Check failed: np.isclose(corr4a.loc['Zero-burial', 'Global freq.'], 0.713, atol=0.001)")
    if not (np.isclose(corr4a.loc['Zero-burial', 'MobiDB'], 0.708, atol=0.001)):
        raise ValueError("Check failed: np.isclose(corr4a.loc['Zero-burial', 'MobiDB'], 0.708, atol=0.001)")

    f4c = pd.read_csv(DATA_DIR / "stability" / "reference_cross_model_gains.csv")
    diff_sf = f4c["d_zero_burial"] - f4c["d_surface_rsa05"]
    if not ((diff_sf > 0).all() and np.isclose(diff_sf.min(), 0.009, atol=0.001) and np.isclose(diff_sf.max(), 0.019, atol=0.001)):
        raise ValueError('Check failed: (diff_sf > 0).all() and np.isclose(diff_sf.min(), 0.009, atol=0.001) and np.isclose(diff_sf.max(), 0.019, atol=0.001)')

    t5 = pd.read_csv(DATA_DIR / "stability" / "megascale238_weight_optimization.csv")
    # The two alpha grids differ. Check their shared unit-weight point.
    unit = t5[t5.reference == "Zero-burial"].set_index("model").sort_index()
    np.testing.assert_allclose(curves.loc[1.0], unit.sp_alpha1, atol=1e-7)
    t5_m = t5.groupby("reference")[["sp_alpha1", "sp_alpha_star"]].mean()
    if not (np.isclose(t5_m.loc['Zero-burial', 'sp_alpha1'], 0.666, atol=0.001)):
        raise ValueError("Check failed: np.isclose(t5_m.loc['Zero-burial', 'sp_alpha1'], 0.666, atol=0.001)")
    if not (np.isclose(t5_m.loc['Zero-burial', 'sp_alpha_star'], 0.673, atol=0.001)):
        raise ValueError("Check failed: np.isclose(t5_m.loc['Zero-burial', 'sp_alpha_star'], 0.673, atol=0.001)")
    if not (np.isclose(t5_m.loc['CATH RSA>=0.5', 'sp_alpha1'], 0.65, atol=0.001)):
        raise ValueError("Check failed: np.isclose(t5_m.loc['CATH RSA>=0.5', 'sp_alpha1'], 0.65, atol=0.001)")
    if not (np.isclose(t5_m.loc['CATH RSA>=0.5', 'sp_alpha_star'], 0.658, atol=0.001)):
        raise ValueError("Check failed: np.isclose(t5_m.loc['CATH RSA>=0.5', 'sp_alpha_star'], 0.658, atol=0.001)")

    oat = pd.read_csv(DATA_DIR / "reference" / "oat_geometric_sensitivity.csv")
    if not (len(oat) == 24):
        raise ValueError('Check failed: len(oat) == 24')
    defaults = oat[oat.config_id == "default"]
    np.testing.assert_allclose(defaults[["ms238_rho", "fireprot_rho", "tmdb2_hf411_rho"]],
                               np.tile([.666099, .501967, .414311], (5, 1)), atol=1e-6)
    print(f"Alternative references (Zero-burial > Surface in 8/8 models, +{diff_sf.min():.3f} to +{diff_sf.max():.3f}) & 24 OAT settings: PASS.")

    print("\n=== 4. ProteinGym Phenotype Dependence (Fig. 4, Fig. S2A, Fig. S4, Table S7) ===")
    pg = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym217_summary.csv")
    pg_raw = pg[pg["regime"] == "Raw"]
    pg_zb = pg[pg["regime"] == "Zero-burial"]
    if not (np.isclose(pg_raw['Function_Stability'].mean(), 0.59, atol=0.001)):
        raise ValueError("Check failed: np.isclose(pg_raw['Function_Stability'].mean(), 0.59, atol=0.001)")
    if not (np.isclose(pg_zb['Function_Stability'].mean(), 0.674, atol=0.001)):
        raise ValueError("Check failed: np.isclose(pg_zb['Function_Stability'].mean(), 0.674, atol=0.001)")
    if not (np.isclose(pg_raw['Function_Binding'].mean(), 0.379, atol=0.001)):
        raise ValueError("Check failed: np.isclose(pg_raw['Function_Binding'].mean(), 0.379, atol=0.001)")
    if not (np.isclose(pg_zb['Function_Binding'].mean(), 0.325, atol=0.001)):
        raise ValueError("Check failed: np.isclose(pg_zb['Function_Binding'].mean(), 0.325, atol=0.001)")
    if not (np.isclose(pg_raw['Depth_2'].mean(), 0.322, atol=0.001)):
        raise ValueError("Check failed: np.isclose(pg_raw['Depth_2'].mean(), 0.322, atol=0.001)")
    if not (np.isclose(pg_zb['Depth_2'].mean(), 0.464, atol=0.001)):
        raise ValueError("Check failed: np.isclose(pg_zb['Depth_2'].mean(), 0.464, atol=0.001)")

    depth = pg.groupby("regime").mean(numeric_only=True).filter(like="Depth_")
    np.testing.assert_allclose(depth, [[.455, .322, .291, .280, .338],
                                      [.478, .464, .283, .251, .301]], atol=.00051)
    prefs = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym217_exp_pref_20aa.csv")
    corr = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym217_exp_pref_corr.csv")
    keys = ["selection_type", "rsa_bin"]
    empirical = prefs.groupby(keys)[["exp_pref", "neg_ln_p0"]].corr().xs("exp_pref", level=2)
    np.testing.assert_allclose(empirical.neg_ln_p0, corr.set_index(keys).sort_index().r_exp_pref_vs_neg_lnP0)
    trade = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym_reference_tradeoff.csv")
    ids = ["model_key", "regime"]
    for col in ["Function_Stability", "Function_Binding"]:
        np.testing.assert_allclose(trade.set_index(ids).loc[pg.set_index(ids).index, col], pg[col], atol=.000051)

    pg_rsa = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym217_rsa_stratified.csv")
    layers = ["Core_RSA_lt_0.2", "Mid_RSA_0.2_0.5", "Surface_RSA_ge_0.5"]
    rsa = pg_rsa[(pg_rsa.scope == "Single") & pg_rsa.rsa_bin.isin(layers)]
    strata = rsa.groupby(["selection_type", "rsa_bin"])
    assert len(rsa) == 120 and (strata.model_key.nunique() == len(MODEL_ORDER)).all()
    assert (strata.n_variants.nunique() == 1).all()
    counts = strata.n_variants.first().unstack()[layers]
    # Experimental preference profiles retain five observations from one small stratum.
    assert counts.to_numpy().sum() == 696306
    np.testing.assert_array_equal(counts.loc["Stability"], [18426, 26558, 23871])
    np.testing.assert_array_equal(counts.loc["OrganismalFitness"], [173643, 110592, 91176])
    rsa_m = strata.delta_macro.mean().unstack()[layers]
    np.testing.assert_allclose(rsa_m.loc["Stability"], [.106, .119, .062], atol=.0005)
    np.testing.assert_allclose(rsa_m.loc["OrganismalFitness"], [-.001, -.020, -.009], atol=.0005)
    np.testing.assert_allclose(rsa_m.loc[["Binding", "Expression", "Activity"], layers[2]],
                               [-.081, -.072, -.044], atol=.0005)

    pg30 = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym_stability_30models.csv")
    if not (len(pg30) == 30 and (pg30['ci95_lo'] > 0).all()):
        raise ValueError("Check failed: len(pg30) == 30 and (pg30['ci95_lo'] > 0).all()")

    b13 = pd.read_csv(DATA_DIR / "phenotypes" / "proteingym_binding_13assays.csv")
    b_means = b13.groupby("DMS_id")["delta_all_zb_minus_raw"].mean()
    if not (len(b_means) == 13 and int((b_means > 0).sum()) == 5 and (int((b_means < 0).sum()) == 8)):
        raise ValueError('Check failed: len(b_means) == 13 and int((b_means > 0).sum()) == 5 and (int((b_means < 0).sum()) == 8)')
    print("ProteinGym 217 (Stability 0.590->0.674, Binding 0.379->0.325, D2 0.322->0.464, 30/30 Stability models): PASS.")

    print("\n=== 5. Supervised Stability Training Alignment (Fig. 5, Fig. S2B, Table S8) ===")
    fp24 = pd.read_csv(DATA_DIR / "stability" / "fireprot_hf_24models.csv")
    if not (len(fp24) == 24):
        raise ValueError('Check failed: len(fp24) == 24')
    check_s8(fp24)
    ss16 = fp24[fp24["category"] == "Self-supervised"]
    if not (len(ss16) == 16 and (ss16['diff_pooled'] > 0).all()):
        raise ValueError("Check failed: len(ss16) == 16 and (ss16['diff_pooled'] > 0).all()")

    sup_sum = pd.read_csv(DATA_DIR / "supervised" / "supervised_shift_summary.csv")
    sup_vec = pd.read_csv(DATA_DIR / "supervised" / "supervised_shift_20aa.csv")
    r_mpnn = float(np.corrcoef(sup_vec["neg_ln_p0_centered"], sup_vec["thermompnn_shift_hf411"])[0, 1])
    r_dpo = float(np.corrcoef(sup_vec["neg_ln_p0_centered"], sup_vec["proteindpo_shift_hf411"])[0, 1])
    if not (np.isclose(r_mpnn, 0.963, atol=0.001) and np.isclose(r_dpo, 0.942, atol=0.001)):
        raise ValueError('Check failed: np.isclose(r_mpnn, 0.963, atol=0.001) and np.isclose(r_dpo, 0.942, atol=0.001)')
    if not (int(sup_sum['n_chains_411'].iloc[0]) == 411 and int(sup_sum['n_muts_411'].iloc[0]) == 1622638):
        raise ValueError("Check failed: int(sup_sum['n_chains_411'].iloc[0]) == 411 and int(sup_sum['n_muts_411'].iloc[0]) == 1622638")
    print(
        f"FireProt (HF) 16/16 self-supervised positive; ThermoMutDB 2.0 (HF) 411-chain shifts: "
        f"ThermoMPNN r = {r_mpnn:.3f} (R^2 = {r_mpnn**2*100:.1f}%), "
        f"ProteinDPO r = {r_dpo:.3f} (R^2 = {r_dpo**2*100:.1f}%)."
    )

    print("\n=== 6. Single-domain screening (Fig. 6B,C) ===")
    check_1o6x()
    print("\nALL SELECTED SUMMARY CHECKS PASSED.")


if __name__ == "__main__":
    main()
