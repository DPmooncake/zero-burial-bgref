# Zero-Burial Background Calibration (`bgref`)

[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.12.01.770148-b31b1b.svg)](https://www.biorxiv.org/content/10.64898/2026.12.01.770148v1)

Official code, statistical reference parameters, and benchmark summary data for:

> **Zero-Burial Background Calibration for Protein Stability Prediction Across Modeling Paradigms**  
> Yijie Ren, Zhenya Chen\*, and Yi-Xin Huo\* (*bioRxiv*, 2026; doi: [10.64898/2026.12.01.770148](https://www.biorxiv.org/content/10.64898/2026.12.01.770148v1))

Self-supervised protein models across sequence, evolutionary, Potts, inverse-folding, local graph, and multimodal paradigms share a similar 20-amino-acid compositional bias when predicting folding stability ($\Delta\Delta G$ or $\Delta T_{\mathrm{m}}$). Extrapolating residue log-frequencies in folded CATH v4.3 S40 domains (32,757 domains; 5,170,775 residues) along non-local $\mathrm{C}_\alpha$ soft contact density to the zero-burial limit yields a fixed, label-free statistical reference $P_0(a)$:

$$s_{\mathrm{cal}}(\mathrm{wt}\to\mathrm{mt}) = s_{\mathrm{raw}}(\mathrm{wt}\to\mathrm{mt}) - \alpha \sum_{m \in \mathcal{M}} \bigl[\ln P_0(\mathrm{mt}_m) - \ln P_0(\mathrm{wt}_m)\bigr]$$

Applying this fixed reference at unit weight ($\alpha = 1.0$) without parameter tuning reduces shared amino acid compositional bias and improves stability ranking and stabilizing-variant prioritization across MegaScale 238, FireProt (HF), ThermoMutDB 2.0 (HF), and ProteinGym Stability, outperforming alternative label-free references.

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

To re-extract contact-density or full-atom RSA histograms from downloaded CATH v4.3 S40 PDB files:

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

### 3. Verify Manuscript Figures and Supplementary Tables (Figures 1--6, S1--S4; Tables S3--S7)

```bash
python scripts/verify_paper_results.py
```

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
| **ProSST-2048** | Multimodal model | `AE.pt` + `2048.joblib` ([ai4protein/ProSST](https://github.com/ai4protein/ProSST)) | Structure-tokenized masked-marginal $\Delta\ln P$ |
| **S3F** | Multimodal model | `s3f.pth` ([DeepGraphLearning/S3F](https://github.com/DeepGraphLearning/S3F)) | Fusion-only $\Delta\ln P$ (stability benchmarks); official $\mathrm{pLDDT}\ge 70$ fallback on ProteinGym |

> **Important scale and baseline notes**: Official inverse-folding scripts (notably ProteinMPNN and ESM-IF1 `score_log_likelihoods.py`) report **length-averaged** log-likelihoods (`score / L`) by default. Multiply by sequence length $L$ before applying `bgref` at fixed $\alpha = 1.0$ so scores are on the unaveraged natural log-probability scale ($\Delta\ln P$). Disable post-hoc RSA reweighting for StructureDCA when evaluating native Potts scores. For the Dutton et al. (2024) single-residue ($L=1$) ESM-IF1 reference (`P_ESMIF1_L1` in `data/reference/reference_distributions_20aa.csv`), values follow their published initiator-methionine-adjusted vector (`coeff_esmif.csv`).

---

## Repository Structure

```text
zero-burial-bgref/
├── bgref/                     # Lightweight Python library, CLI, and bundled 20-AA reference table
├── data/
│   ├── reference/             # CATH v4.3 histograms, reference distributions (Table S3), OAT sensitivity (Table S6)
│   ├── bias/                  # MegaScale 238 20-AA residuals, RMS bootstrap, and alpha sweep (Fig. 1, Fig. S3)
│   ├── stability/             # MegaScale 238, FireProt (HF), ThermoMutDB 2.0 (HF) results (Figs. 2-4, S1, S2B; Tables S4-S5)
│   ├── phenotypes/            # ProteinGym 217 phenotype, depth, RSA, and binding analyses (Figs. 5, S2A, S4; Table S7)
│   ├── supervised/            # Supervised vs. pretrained 20-AA score shifts on 411 HF chains (Fig. 6)
│   └── README.md              # File-by-file mapping to manuscript figures and tables
├── scripts/
│   ├── fit_zero_burial_cath.py
│   ├── fit_cath_rsa_surface.py
│   └── verify_paper_results.py
├── splits/
│   ├── cath_s40_all_ids.txt   # 32,757 CATH v4.3 S40 domain IDs
│   └── tmdb2_hf411_chains.csv # 411 homology-free ThermoMutDB 2.0 chains (8,169 records)
└── tests/
    └── test_bgref.py
```

Raw per-variant predictions from upstream models and manuscript figure-layout scripts are excluded to keep the repository lightweight.

---

## External Data Sources

Raw protein structures and experimental benchmarks are publicly available from their original authors:

- **CATH v4.3 (S40)**: https://www.cathdb.info/
- **MegaScale**: Tsuboyama et al., *Nature* 2023 (Zenodo `7992926`; MegaScale 238 curated by Tsishyn et al., Zenodo `18955525`)
- **FireProt (HF)**: Stourac et al., *Nucleic Acids Research* 2021; homology-free split from Dieckhaus et al., *PNAS* 2024
- **ThermoMutDB 2.0**: Rodrigues et al., *Nucleic Acids Research* 2026 (411 homology-free chains listed in `splits/tmdb2_hf411_chains.csv`)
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
  url     = {https://www.biorxiv.org/content/10.64898/2026.12.01.770148v1}
}
```

---

## License

MIT License (see [LICENSE](LICENSE)).
