# Zero-Burial Background Calibration (`bgref`)

[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.12.01.770148-b31b1b.svg)](https://doi.org/10.64898/2026.12.01.770148)

Official code, statistical reference parameters, and benchmark summary data for:

> **Zero-Burial Background Calibration for Protein Stability Prediction Across Modeling Paradigms**  
> Yijie Ren, Zhenya Chen\*, and Yi-Xin Huo\* (*bioRxiv*, 2026; doi: [10.64898/2026.12.01.770148](https://doi.org/10.64898/2026.12.01.770148))

Figure and table numbers below follow the revised manuscript and its Supplementary Material (SI). The DOI above links to the preprint.

Self-supervised protein models across sequence, evolutionary, Potts, inverse-folding, local graph, and multimodal paradigms share a similar 20-amino-acid compositional bias when predicting folding stability ($\Delta\Delta G$ or $\Delta T_{\mathrm{m}}$). Extrapolating residue log-frequencies in folded CATH v4.3 S40 domains (32,757 domains; 5,170,775 residues) along non-local $\mathrm{C}_\alpha$ soft contact density to the zero-burial limit yields a fixed, label-free statistical reference $P_0(a)$:

$$s_{\mathrm{cal}}(\mathrm{wt}\to\mathrm{mt}) = s_{\mathrm{raw}}(\mathrm{wt}\to\mathrm{mt}) - \alpha \sum_{m \in \mathcal{M}} \bigl[\ln P_0(\mathrm{mt}_m) - \ln P_0(\mathrm{wt}_m)\bigr]$$

At unit weight, calibration improved mean stability ranking and screening hit rates across eight self-supervised models on MegaScale 238, FireProt (HF), and ThermoMutDB 2.0 (HF). All 30 models in the ProteinGym Stability comparison improved in rank correlation.

---

## Installation

Only `numpy` and `pandas` are required for calibration, unit tests, and benchmark verification (no PyTorch or GPU needed):

```bash
pip install -r requirements.txt
pip install -e .
```

To recompute full-atom CATH Shrake-Rupley RSA histograms directly from PDB files (`scripts/fit_cath_rsa_surface.py --pdb-dir`), install the optional `sasa` extra (`biopython`):

```bash
pip install -e ".[sasa]"
```

---

## Quickstart

### Python API

```python
from bgref import apply_zero_burial

mutations = ["G10W", "D25C", "G10W:D25C"]
raw_scores = [-3.10, -2.40, -5.80]  # unaveraged natural log-probability differences (higher = more favorable)

calibrated = apply_zero_burial(raw_scores, mutations, convention="fitness", alpha=1.0)
```

Use `convention="ddg_destab"` if your raw scores are oriented toward destabilization (higher = more destabilizing, e.g., $\Delta\Delta G_{\mathrm{destab}}$ or raw Potts $\Delta E$).

Alternative fixed reference distributions evaluated in the paper (`global_freq`, `mobidb`, `cath_surface_rsa05`, `proteinmpnn_l1`, `esmif1_l1`) can be selected via the `reference` argument.

### Command-Line Interface

```bash
python -m bgref \
  --input predictions.csv \
  --output predictions_zero_burial.csv \
  --mutation-col mutant \
  --score-col raw_score \
  --convention fitness
```

### Reproduce the 1O6X screening example (Figure 6B,C)

Section 3.6 uses 1,356 measured single mutants of the activation domain of human procarboxypeptidase A2 (PDB [1O6X](https://www.rcsb.org/structure/1O6X), chain A, residues 8–79). The [input table](data/stability/megascale_1o6x_single_mutants.csv) includes experimental values and three sets of raw scores. Run the following command from the repository root.

```bash
python scripts/reproduce_1o6x_screening.py --output-dir results/1o6x
```

The script applies `bgref` to each model's scores and selects 50 candidates before and after zero-burial calibration (ZB). A hit is a selected variant with a measured $\Delta\Delta G_{\mathrm{destab}} < 0$.

| Model | Raw hits | Calibrated hits |
| --- | ---: | ---: |
| ESM-IF1 | 29 | 37 |
| ProteinMPNN | 31 | 45 |
| Pythia | 31 | 41 |

The output directory contains amino acid frequencies (`composition_pct.csv`), cumulative counts (`cumulative_counts.csv`), hit totals (`hits.csv`) and the six ranked lists (`top50_by_model.csv`). Omit `--output-dir` to print the hit counts only. See the [data notes](data/README.md#1o6x-screening-data) for numbering, score conventions and attribution.

---

## Scope and Practical Guidance

1. **Score scale**: Unit-weight ($\alpha = 1.0$) calibration applies directly to **unaveraged natural log-probability differences** (base $e$) from self-supervised protein models. Do not apply unit-weight calibration directly to length-averaged scores, $z$-scored ensembles, or supervised stability models.
2. **Target phenotype**: Recommended for **protein folding stability** ($\Delta\Delta G$ and $\Delta T_{\mathrm{m}}$). Because $P_0(a)$ reflects natural amino acid preferences beyond folding stability, removing it can degrade predictions for **binding and expression at solvent-exposed sites**.

---

## Reproducing Reference Fitting and Verifying Results

### 1. Run Unit and End-to-End Tests

```bash
python -m unittest discover -s tests -v
```

### 2. Verify Exact WLS Fitting of the Zero-Burial (Table S3) and CATH RSA References

```bash
python scripts/fit_zero_burial_cath.py \
  --from-bins data/reference/cath_burial_bins.csv \
  --verify bgref/zero_burial_20aa.csv

python scripts/fit_cath_rsa_surface.py \
  --from-bins data/reference/cath_rsa_bins.csv \
  --verify data/reference/cath_rsa_reference_20aa.csv
```

The bundled histograms are the reproducible starting point. The optional commands below estimate new histograms from CATH v4.3 S40 PDB files. Residue selection, alternate conformers and floating-point precision can change bin counts. Add `--verify` with the corresponding reference path above to require agreement with every published count and fitted value. Missing split files or domain IDs cause an error.

```bash
python scripts/fit_zero_burial_cath.py \
  --pdb-dir /path/to/cath_s40_pdbs \
  --split-file splits/cath_s40_all_ids.txt \
  --output zero_burial_recomputed.csv

python scripts/fit_cath_rsa_surface.py \
  --pdb-dir /path/to/cath_s40_pdbs \
  --split-file splits/cath_s40_all_ids.txt \
  --output cath_rsa_recomputed.csv
```

For an existing single-chain coordinate cache, use `python scripts/fit_zero_burial_cath.py --coordinate-cache graph.npz --verify bgref/zero_burial_20aa.csv` with PyTorch (tested with CPU float32, 2.3.1). The external NPZ contains integer `lengths` per domain and a numeric `data` matrix with seven columns per residue (Cα x, y, z in Å, contiguous position, author residue number, chain index, and zero-based amino acid index in `ACDEFGHIKLMNPQRSTVWY` order). The cache is not distributed.

### 3. Check selected results in Figures 1–6, Figures S1–S4 and Tables S3–S8

These checks compare the published summaries and recompute statistics available from the bundled data. They do not run upstream inference, repeat homology searches or regenerate bootstrap samples.

```bash
python scripts/verify_paper_results.py
python scripts/summarize_scale_matched.py --output tableS8_rebuilt.csv
```

- **Figure 2D.** FireProt (HF) uses SPURS for single substitutions. ThermoMutDB 2.0 (HF) uses SPURS for single substitutions and SPURS-multi for multiple substitutions.
- **Figure 4B.** ProteinGym single mutants are mapped to their structure ranges before grouping by solvent accessibility. The [data notes](data/README.md#proteingym-exposure-strata) describe the mapping and aggregation.
- **Figure 6A and Table S4.** For MegaScale 238, we compute each metric within each domain, average within each of the 154 sequence clusters, then average equally across clusters. FireProt (HF) pools all variants. ThermoMutDB 2.0 (HF) weights the four endpoint and mutation-depth groups by record count. Screening curves show means and standard errors across eight models.
- **Figure S2B and Table S8.** Figure S2B applies unit weight to native scores as a diagnostic. Table S8 uses destabilization-oriented scores $s$ and $B=\ln[P_0(\mathrm{mt})/P_0(\mathrm{wt})]$. Each method receives $s+\lambda\,\sigma(s)B/\sigma(B)$ across 2,578 FireProt (HF) variants. The sweep uses 41 strengths from 0 to 1 in steps of 0.025. The final statistic averages each method’s own maximum gain within its group.
- **Extended FireProt models.** SaProt (650M) uses Foldseek 3Di tokens without pLDDT masking on experimental structures. ESM3-open uses `biohub/esm3-sm-open-v1` (1.4B).

---

## Upstream Core Models and Scoring Protocols

| Model | Paradigm | Official Release / Checkpoint | Mutation Score |
| :--- | :--- | :--- | :--- |
| **ESM-2 (650M)** | Sequence language model | `esm2_t33_650M_UR50D` ([facebookresearch/esm](https://github.com/facebookresearch/esm)) | Masked-marginal $\Delta\ln P$ summed across sites |
| **GEMME** | Evolutionary model | Official release ([Laine Lab / ProteinGym](https://github.com/OATML-Markslab/ProteinGym)) | Combined epistatic and independent evolutionary score |
| **StructureDCA** | Potts model | Official release ([3BioCompBio/StructureDCA](https://github.com/3BioCompBio/StructureDCA)) | Contact-regularized Potts $\Delta E$ without RSA reweighting |
| **ESM-IF1** | Inverse folding | `esm_if1_gvp4_t16_142M_UR50` ([facebookresearch/esm](https://github.com/facebookresearch/esm)) | Autoregressive full-sequence $\Delta\ln P$ (multiply length-averaged output by $L$) |
| **ProteinMPNN** | Inverse folding | `v_48_020.pt` ([dauparas/ProteinMPNN](https://github.com/dauparas/ProteinMPNN)) | Full-sequence $\Delta\ln P$ averaged over 8 decoding orders (multiply length-averaged output by $L$) |
| **Pythia** | Local graph model | `pythia-c.pt` + `pythia-p.pt` ([Wublab/Pythia](https://github.com/Wublab/Pythia)) | Equal-weight masked-marginal $\Delta\ln P$ |
| **ProSST-2048** | Multimodal model | `AI4Protein/ProSST-2048` + `AE.pt` + `2048.joblib` ([ai4protein/ProSST](https://github.com/ai4protein/ProSST)) | Structure-tokenized masked-marginal $\Delta\ln P$ |
| **S3F** | Multimodal model | `s3f.pth` ([DeepGraphLearning/S3F](https://github.com/DeepGraphLearning/S3F)) | Fusion-only $\Delta\ln P$ (stability benchmarks); ESM-2 fallback at sites with pLDDT below 70 on ProteinGym |

> **Important scale and baseline notes**: Official inverse-folding scripts (notably ProteinMPNN and ESM-IF1 `score_log_likelihoods.py`) report **length-averaged** log-likelihoods (`score / L`) by default. Multiply by sequence length $L$ before applying `bgref` at fixed $\alpha = 1.0$ so scores are on the unaveraged natural log-probability scale ($\Delta\ln P$). Disable post-hoc RSA reweighting for StructureDCA when evaluating native Potts scores. For the Dutton et al. (2024) single-residue ($L=1$) ESM-IF1 reference (`P_ESMIF1_L1` in `data/reference/reference_distributions_20aa.csv`), values follow their published initiator-methionine-adjusted vector (`coeff_esmif.csv`).

---

## Repository Structure

```text
zero-burial-bgref/
├── bgref/                     # Lightweight Python library, CLI, and bundled 20-AA reference table
├── data/
│   ├── reference/             # CATH v4.3 histograms, reference distributions (Table S3), OAT sensitivity (Table S6)
│   ├── bias/                  # MegaScale 238 20-AA residuals, RMS bootstrap, and alpha sweep (Fig. 1, Fig. S3)
│   ├── stability/             # MegaScale 238, FireProt (HF), ThermoMutDB 2.0 (HF) results (Figs. 2, 3, 6, S1, S2B and Tables S4, S5, S8)
│   ├── phenotypes/            # ProteinGym 217 phenotype, depth, RSA, and binding analyses (Figs. 4, S2A, S4 and Table S7)
│   ├── supervised/            # Supervised vs. pretrained 20-AA score shifts on 411 HF chains (Fig. 5)
│   └── README.md              # File-by-file mapping to manuscript figures and tables
├── scripts/
│   ├── fit_zero_burial_cath.py
│   ├── fit_cath_rsa_surface.py
│   ├── reproduce_1o6x_screening.py
│   ├── summarize_scale_matched.py
│   └── verify_paper_results.py
├── splits/
│   ├── cath_s40_all_ids.txt       # 32,757 CATH v4.3 S40 domain IDs
│   ├── megascale238_clusters.csv  # 238 MegaScale domains mapped to 154 CD-HIT 80% clusters
│   ├── fireprot_hf_variants.csv   # 2,578 FireProt (HF) variant keys (no experimental labels)
│   ├── tmdb2_hf411_chains.csv     # 411 homology-filtered ThermoMutDB 2.0 chains (8,169 records)
│   └── tmdb2_hf411_variants.csv   # 8,169 ThermoMutDB 2.0 (HF) variant keys (no experimental labels)
└── tests/
    └── test_bgref.py
```

Per-variant scores are included for the 1O6X example. Other benchmarks are distributed as summaries. Figure layout scripts are excluded.

---

## External Data Sources

Raw protein structures and experimental benchmarks are publicly available from their original authors:

- **CATH v4.3 (S40)**: https://www.cathdb.info/
- **MegaScale** [Tsuboyama et al., 2023](https://doi.org/10.5281/zenodo.7992926) and the [MegaScale 238 subset curated by Tsishyn et al.](https://doi.org/10.5281/zenodo.18955525)
- **FireProt (HF)**: Stourac et al., *Nucleic Acids Research* 2021. [Download the homology-free split (CSV)](https://raw.githubusercontent.com/Kuhlman-Lab/ThermoMPNN/370f76ec62bd929f7425e311d8df04a0d094990f/data_all/testing/fireprot_HF.csv) from Dieckhaus et al., *PNAS* 2024.
- **ThermoMutDB 2.0**: Rodrigues et al., *Nucleic Acids Research* 2026. [Download the current database (CSV)](https://thermomutdb.pathotrack.health/downloads/thermomutdb.csv). Our homology-filtered benchmark includes [411 chains](splits/tmdb2_hf411_chains.csv) and [8,169 records](splits/tmdb2_hf411_variants.csv).
- **ProteinGym 217**: Notin et al., *NeurIPS* 2023 (https://proteingym.org/)
- **MobiDB disorder reference**: Piovesan et al., *Nucleic Acids Research* 2021; Frellsen et al., *NeurIPS* 2025

---

## Citation

```bibtex
@article{ren2026zeroburial,
  title   = {Zero-Burial Background Calibration for Protein Stability Prediction Across Modeling Paradigms},
  author  = {Ren, Yijie and Chen, Zhenya and Huo, Yi-Xin},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.12.01.770148},
  url     = {https://doi.org/10.64898/2026.12.01.770148}
}
```

---

## License

The code is released under the [MIT License](LICENSE). See [data attribution](data/README.md#1o6x-screening-data) for the experimental measurements in the 1O6X example.
