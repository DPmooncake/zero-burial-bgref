# Data Directory Guide

This directory contains the curated numerical tables supporting the manuscript *Zero-burial background calibration improves zero-shot protein stability prediction across modeling paradigms*.

## Subdirectories

- **`00_reference_distributions/`**
  - `cath_empirical_burial_bins.csv`: Empirical $20 \times 41$ $C_\alpha$ soft-contact burial histogram across 26,205 CATH v4.3 S40 training domains (4,138,599 residues). Used by `scripts/fit_zero_burial_cath.py` to reproduce Table S2 exactly.
  - `zero_burial_reference_20aa.csv`: Complete 20-AA zero-burial reference parameters ($P_0$, $-\ln P_0$, slope $\hat{\beta}_a$, Global freq., MobiDB, Rose burial; Table S2).
  - `cath_train_rsa_bins.csv` & `cath_rsa_reference_20aa.csv`: Full-atom Shrake-Rupley RSA histogram and direct surface frequencies ($\mathrm{RSA} \ge 0.5\text{--}0.9$) across 26,203 CATH v4.3 training domains (4,120,765 residues). Used by `scripts/fit_cath_rsa_surface.py`.
  - `continuous_reference_*`: Sensitivity check across $C_\alpha$ contact-kernel parameterizations ($r_c, \tau$).

- **`01_background_bias_audit/`**
  - `megascale238_20aa_*`: Per-model 20-AA residual bias audit, cross-model bias similarity matrix, $\alpha$ sweep curves (Fig. 1, Fig. S1C), and kernel ablations.
  - `megascale115_23models_unsupervised_vs_supervised.csv` & `megascale115_scale_matched_lambda_23models.csv`: Negative-control separation of 15 unsupervised models vs. 6 supervised and 2 untrained biophysical $\Delta\Delta G$ models on MegaScale 115 (Fig. S1B, Table S5b).

- **`02_megascale_stability_and_epistasis/`**
  - `megascale238_*`: Cluster-weighted Spearman summaries, CD-HIT-80 paired cluster-bootstrap CIs (Table S3a), matched single- vs. multi-point deltas (131 domains / 104 clusters), burial-stratified metrics (Fig. S2A), and $<30\%$ CATH low-homology MegaScale subset (Table S3b, Fig. S3A).
  - `megascale_d_double_mutant_epistasis_6models.csv`: MegaScale-D double-mutant total and specific pairwise epistasis invariance audit (Fig. S2B).

- **`03_external_crystal_and_engineering/`**
  - `external_s669_ptmul_summary_8models.csv` & `external_s669_ptmul_pdb_bootstrap_8models.csv`: S669 ($n=667$, 94 PDBs), PTMUL ($n=914$, 90 PDBs), and S669 $<30\%$ CATH ($n=190$, 12 PDBs) pooled and macro Spearman correlations with mutation-level and PDB-level paired bootstrap 95% CIs (Table S3b, Fig. 3A, Fig. S3A).
  - `s669_lt30_lopo_8models.csv`: Leave-one-PDB-out checks on S669 $<30\%$ CATH (12/12 positive for all 8 models).
  - `cath_train_homology_audit.csv`: Global/local MMseqs2 sequence-identity audit of the 94 S669 PDB chains against CATH v4.3 training domains.
  - `stabilizing_screening_curves_8models.csv` & `stabilizing_discovery_metrics.csv`: Stabilizing variant hit-rate curves at Top 5%--30% (Fig. 3B) and Top-10% subset metrics.

- **`04_reference_state_comparisons/`**
  - `reference_20aa_vectors.csv` & `reference_20aa_correlations.csv`: Unified 20-AA reference vectors (using the official published Dutton et al. 2024 global $L=1$ CSV vectors, with the initiator-methionine-adjusted `coeff_esmif.csv` rather than `coeff_esmif_raw.csv` for `peptone_esmif_L1`) and $6 \times 6$ Pearson correlation matrix (Fig. 4A).
  - `inverse_folding_peptone_megascale.csv` & `inverse_folding_peptone_external.csv`: Inverse-folding comparisons on MegaScale, S669, and PTMUL (Fig. 4B).
  - `megascale238_all_references_8models.csv` & `megascale238_all_references_ci_8models.csv`: Cross-paradigm MegaScale 238 reference comparisons across all 8 models (Fig. 4C, Table S3a).
  - `megascale238_ref_ablation_alpha_tuned_8models.csv`, `megascale238_background_only_baseline.csv`, & `external_rsa_surface_8models.csv`: Fixed $\alpha = 1.0$ vs. oracle $\alpha^*$ direction-versus-magnitude ablations and direct CATH RSA cutoff comparisons (Table S5a).

- **`05_proteingym_phenotype_divergence/`**
  - `proteingym_217_official_summary_8models.csv`, `proteingym_217_paired_bootstrap_8models.csv`, `proteingym_217_per_assay_spearman_8models.csv`: Official two-stage macro-Spearman summaries across all 217 ProteinGym DMS assays, mutation depths D1--D5+, and paired stratified bootstrap CIs (Fig. 5A, Table S4).
  - `proteingym_217_rsa_stratified_8models.csv`, `proteingym_217_experimental_rsa_20aa_pref.csv`, & `proteingym_217_within_site_rsa_20aa_8models.csv`: Solvent-exposure stratification (Fig. 5B) and model-independent experimental 20-AA surface preference sign reversal (Fig. 5C--D, Table S4). Note: `proteingym_217_experimental_rsa_20aa_pref.csv` aggregates all experimental single mutants ($n=6,814$ on Binding Surface, matching Fig. 5C--D and Table S4: Binding $+0.482 \to -0.657$, Expression $+0.552 \to -0.541$, Stability $+0.832 \to +0.446$), whereas `proteingym_217_within_site_rsa_20aa_8models.csv` evaluates per-model residual bias on the slightly smaller 8-model common intersection ($n=6,767$ on Binding Surface).
  - `proteingym_217_binding_13assays_8models.csv` & `proteingym_217_reference_macro_8models.csv`: Per-assay analysis of all 13 Binding assays and monotonic reference-strength trajectories (Fig. S4).
  - `proteingym_30families_stability_ci.csv`, `proteingym_95models_scale_audit.csv`, & `published_proteingym_baselines.csv`: Extended 30-model Stability panel and 95-model official ProteinGym scale-regime audit (Fig. S1A).
