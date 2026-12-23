# Manuscript Benchmark and Reference Data

These summary tables, histograms and 1O6X records support Figures 1–6, Figures S1–S4 and Tables S3–S8. Tables S1 and S2 describe the models and datasets in the SI.

## `reference/`

| File | Description | Manuscript Link |
| :--- | :--- | :--- |
| `cath_burial_bins.csv` | Empirical residue count histogram across non-local $\mathrm{C}_\alpha$ soft contact density bins ($32{,}757$ CATH v4.3 S40 domains; $5{,}170{,}775$ residues) | Fig. 1B, Methods 2.2 |
| `cath_rsa_bins.csv` | Full-atom Shrake-Rupley RSA count histogram ($32{,}755$ CATH domains; $5{,}080{,}472$ residues) | Methods 2.2, Section S1.1 |
| `cath_rsa_reference_20aa.csv` | Direct CATH surface amino acid reference distributions across RSA thresholds | Methods 2.2, Table S5 |
| `cath_reference_metadata.json` | CATH domain and residue counts, bin width, fitting range, minimum bin count, and fraction of residues used for fitting | Section S1.1 |
| `reference_distributions_20aa.csv` | Six fixed 20-AA reference distributions, centered $-\ln P_0$, and Tsuboyama et al. 19-AA offsets (in natural-log units) | Table S3 |
| `reference_pairwise_correlations.csv` | Pairwise 20-AA Pearson correlation matrix among the six fixed reference negative log-frequencies | Fig. 3A |
| `oat_geometric_sensitivity.csv` | One-at-a-time geometric parameter sensitivity across 24 rows (the default recurs in each parameter block, and zero smoothness uses integer bins) on MegaScale 238, FireProt (HF), and ThermoMutDB 2.0 (HF) | Table S6 |

## `bias/`

| File | Description | Manuscript Link |
| :--- | :--- | :--- |
| `megascale238_20aa_residuals.csv` | Per-model 20-AA mean standardized single-mutant residuals ($s_z - y_z$, macro-averaged across MegaScale 238 domains) | Fig. 1A |
| `megascale238_bias_audit.csv` | Per-model 20-AA residual RMS and Pearson $r$ against $-\ln P_0$ before and after calibration | Fig. 1A, 1C |
| `megascale238_rms_bootstrap.csv` | Paired CD-HIT 80% cluster-bootstrap 95% CIs (4,000 draws, seed 42) for 20-AA residual RMS | Fig. 1C |
| `megascale238_bias_controls.json` | Pairwise residual correlation statistics (median $r = 0.891$ across 28 model pairs) and within-site checks | Results 3.1 |
| `megascale238_alpha_sweep.csv` | Calibration weight $\alpha \in [0, 2]$ (step 0.05) sweep for 20-AA residual RMS and Spearman $\rho$ gains | Fig. S3 |

## `stability/`

| File | Description | Manuscript Link |
| :--- | :--- | :--- |
| `megascale238_cluster_summary.csv` | Cluster-weighted Spearman $\rho$ and Pearson $r$ for All, Single-point, and Multi-point MegaScale 238 variants | Fig. 2A, 2B |
| `megascale238_cluster_deltas.csv` | Cluster-level mean $\Delta\rho$ across eight core models (154 All/Single clusters; 104 Multi clusters) | Fig. 2C |
| `megascale238_burial_stratified.csv` | MegaScale 238 single-mutant Spearman $\rho$ across Core, Intermediate, and Surface RSA strata | Fig. S1A |
| `multimetric_stability_summary.csv` | Complete Spearman $\rho$ (with 95% paired bootstrap CIs), Pearson $r$, AUROC, Hit@10% (%), for eight models on three benchmarks, plus four supervised Spearman baselines on the two external benchmarks | Table S4, Fig. 2D |
| `spurs_tmdb2_splits.csv` | SPURS and SPURS-multi record counts and Spearman correlations by endpoint and mutation depth | Fig. 2D, Table S1 |
| `fireprot_hf_scale_matched_24models.csv` | Pooled Spearman changes for each method and relative correction strength. `s3f` corresponds to `s3f_fusion` in Figure S2B. | Table S8 |
| `fireprot_hf_scale_matched_summary.csv` | Group means and ranges at each strength and for per-method maxima | Table S8 |
| `external_supervised_comparison.csv` | Eight core self-supervised models (Raw and calibrated) versus four MegaScale-supervised models on FireProt (HF) and ThermoMutDB 2.0 (HF) | Fig. 2D |
| `stabilizing_screening_curves.csv` | Eight-model mean stabilizing mutation hit rates and SE across Top 5--30% candidate budgets | Fig. 6A |
| `megascale_1o6x_single_mutants.csv` | Measured stability changes and three sets of raw model scores for 1,356 single mutants | Fig. 6B,C, Section 3.6 |
| `low_homology_lt30_cath.csv` | Performance on benchmark subsets sharing $<30\%$ global sequence identity with CATH v4.3 | Fig. S1B |
| `fireprot_hf_24models.csv` | Extended FireProt (HF) evaluation across 16 self-supervised, 6 supervised, and 2 biophysical methods at native scale | Fig. S2B |
| `reference_benchmarks_comparison.csv` | Eight-model mean Spearman $\rho$ for raw scores and six calibrations on MegaScale 238, FireProt (HF), and ThermoMutDB 2.0 (HF) | Fig. 3B |
| `reference_cross_model_gains.csv` | Per-model Spearman gains ($\Delta\rho$ over Raw) on MegaScale 238 across alternative references | Fig. 3C |
| `megascale238_weight_optimization.csv` | Fixed $\alpha = 1$ versus post hoc optimized $\alpha^* \in [0, 3.5]$ (step 0.1) across seven fixed references on MegaScale 238 | Table S5 |

### 1O6X screening data

[megascale_1o6x_single_mutants.csv](stability/megascale_1o6x_single_mutants.csv) contains the 1,356 measured single mutants of `1o6x_A_8-79` in MegaScale 238. Each row represents one experimental record in the original scoring order.

| Column | Meaning |
| --- | --- |
| `mut_id` | Source record identifier |
| `mutation_fasta` | Substitution numbered from 1 in the measured 72-residue construct |
| `pdb_mutation` | Same substitution using chain A residue numbers in [PDB 1O6X](https://www.rcsb.org/structure/1O6X), with a position offset of +7 |
| `ddG_destab_kcal_mol` | Experimental stability change in kcal/mol, oriented so that negative values indicate stabilization |
| `ESM-IF1_raw_destab`, `ProteinMPNN_raw_destab`, `Pythia_raw_destab` | Model scores before calibration, oriented toward destabilization. Lower scores rank first. These scores are on the models' own scales. |

[The reproduction script](../scripts/reproduce_1o6x_screening.py) applies unit-weight calibration using `convention="ddg_destab"`. It ranks each list independently, retaining input order for ties. Figure 6B averages the three model-specific frequencies of the introduced amino acids. Its experimental reference uses the 50 lowest measured values. Figure 6C counts the selected candidates cumulatively by measured stability change. The hit count uses the strict zero threshold. The separate `experimental_top50` column in the output reports overlap with the experimental reference.

The experimental records are adapted from [Tsuboyama et al.](https://doi.org/10.5281/zenodo.7992926) using the MegaScale subset curated by [Tsishyn et al.](https://doi.org/10.5281/zenodo.18955525). Both source datasets are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected this domain's single mutants, standardized the sign convention, mapped residue numbers and added our model scores.

## `phenotypes/`

| File | Description | Manuscript Link |
| :--- | :--- | :--- |
| `proteingym217_summary.csv` | Eight-model ProteinGym 217 Spearman $\rho$ across five functional phenotypes and mutation depths D1--D5+ | Fig. 4A, Table S7 |
| `proteingym217_rsa_stratified.csv` | Single-mutant ProteinGym $\Delta\rho$ stratified by mutated-site RSA (Core, Intermediate, Surface) | Fig. 4B |
| `proteingym217_exp_pref_corr.csv` | Pearson correlations between experimental 20-AA preferences and $-\ln P_0$ by phenotype and RSA stratum | Fig. 4C |
| `proteingym217_exp_pref_20aa.csv` | Site-centered experimental 20-AA preferences across phenotypes and RSA strata | Fig. 4D |
| `proteingym_stability_30models.csv` | Extended 30-model evaluation across 66 ProteinGym Stability assays with UniProt bootstrap 95% CIs | Fig. S2A |
| `proteingym_binding_13assays.csv` | Per-assay $\Delta\rho$ and substitution-event core percentages (`all_site_core_frac`) across 13 ProteinGym Binding assays | Fig. S4A |
| `proteingym_reference_tradeoff.csv` | Six background references compared on 66 Stability and 13 Binding assays | Fig. S4B |

### ProteinGym exposure strata

Figure 4B uses 696,306 single mutants. We map positions relative to the first residue in each ProteinGym structure range and use the structure alias PSAE_SYNP2 for PSAE_PICP2. The updated calculation includes each assay stratum with at least ten single mutants. We average assays within each UniProt entry and phenotype, then average across entries with equal weight. The paired intervals use 4,000 UniProt bootstrap samples (seed 42). The experimental profiles in Figure 4C,D retain five additional single mutants from the intermediate stratum of GCN4.

## `supervised/`

| File | Description | Manuscript Link |
| :--- | :--- | :--- |
| `supervised_shift_summary.csv` | Correlation summary for ProteinMPNN $\to$ ThermoMPNN and ESM-IF1 $\to$ ProteinDPO on 411 HF chains (and 472-chain sensitivity check) | Fig. 5, Section S1.4 |
| `supervised_shift_20aa.csv` | 20-AA mean standardized score shifts ($z_{\mathrm{pre}} - z_{\mathrm{sup}}$) across 1,622,638 single substitutions on 411 ThermoMutDB 2.0 (HF) chains | Fig. 5 |
