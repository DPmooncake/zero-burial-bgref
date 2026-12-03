# Zero-Burial Background Reference (`bgref`)

[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.12.01.770148-b31b1b.svg)](https://www.biorxiv.org/content/10.64898/2026.12.01.770148v1)

Official code, statistical reference parameters, and benchmark summary data for:

> **Zero-burial background calibration improves zero-shot protein stability prediction across modeling paradigms**  
> Yijie Ren, Zhenya Chen\*, and Yi-Xin Huo\* (*bioRxiv*, 2026; doi: [10.64898/2026.12.01.770148](https://www.biorxiv.org/content/10.64898/2026.12.01.770148v1))

Self-supervised protein models across sequence, evolutionary, Potts, inverse-folding, geometric, and multimodal paradigms share a similar 20-amino-acid background bias when predicting folding stability ($\Delta\Delta G$). Extrapolating residue log-frequencies in folded CATH v4.3 domains toward vanishing non-local $C_\alpha$ contacts ($n_{\mathrm{soft}} \to 0$) yields a fixed, label-free statistical reference $P_0(a)$:

$$s_{\mathrm{cal}}(\mathrm{wt}\to\mathrm{mt}) = s_{\mathrm{raw}}(\mathrm{wt}\to\mathrm{mt}) - \sum_{m \in \mathcal{M}} \bigl[\ln P_0(\mathrm{mt}_m) - \ln P_0(\mathrm{wt}_m)\bigr]$$

Applying this fixed unit-weight ($\alpha = 1.0$) subtraction improves zero-shot stability ranking across all eight evaluated core models on MegaScale, S669, PTMUL, and ProteinGym Stability, with larger gains on multi-point variants.

---

## Installation

Only `numpy` and `pandas` are required for calibration and table verification (no PyTorch or GPU needed):

```bash
pip install -r requirements.txt
pip install -e .
```

To recompute full-atom CATH Shrake-Rupley RSA histograms directly from PDB files (`fit_cath_rsa_surface.py --pdb-dir`), install the optional `biopython` extra:

```bash
pip install -e ".[sasa]"
```

## What This Repository Provides

This repository provides:
1. The lightweight **`bgref`** Python library and CLI for applying the fixed zero-burial correction to single- and multi-point mutation scores (supporting standard numbering and PDB insertion codes such as `A52aG`).
2. Self-contained **from-scratch CATH reference-fitting scripts** (`fit_zero_burial_cath.py` and `fit_cath_rsa_surface.py`) that reproduce the 20-AA zero-burial parameters (Table S2) and direct CATH surface RSA distributions either from the bundled empirical histograms or from downloaded CATH v4.3 S40 PDB files.
3. Curated **manuscript benchmark summary tables** (`data/`, see `data/README.md`) and an automated verification script (`verify_manuscript_tables.py`) checking the reported numbers in Tables S2--S5 and Figs. 1--5 / S1--S4.

Raw per-variant predictions from the eight upstream protein models (which are generated using each model's official release under the protocols listed below) and manuscript figure-layout scripts are not bundled in this lightweight release.

---

## Quickstart

### Python API (5 lines)

```python
from bgref import apply_zero_burial

mutations = ["G10W", "D25C", "G10W:D25C"]
raw_scores = [-3.10, -2.40, -5.80]  # un-averaged natural log-odds (higher = more stable)

corrected = apply_zero_burial(raw_scores, mutations, convention="fitness", alpha=1.0)
```

Use `convention="ddg_destab"` if your raw scores follow the destabilization sign convention (higher = more destabilizing, e.g., $\Delta\Delta G_{\mathrm{destab}}$ or raw Potts $\Delta E$).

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

1. **Score scale**: Designed for **un-averaged natural log-odds** (base $e$) from unsupervised / self-supervised natural-protein models. Do not apply unit-weight ($\alpha = 1.0$) subtraction directly to length-averaged scores, $z$-scored ensembles, or stability-calibrated supervised and biophysical $\Delta\Delta G$ models.
2. **Target phenotype**: Recommended for **thermodynamic folding stability ($\Delta\Delta G$)** prediction. Because $P_0(a)$ reflects natural solvent-exposed amino-acid preferences (including solubility and interface constraints), subtracting it globally can degrade predictions on solvent-exposed binding, expression, or live-cell abundance assays.

---

## Reproducing Reference Fitting and Verifying Manuscript Tables

### 1. Run Unit and Reference-Reproduction Tests

```bash
python -m unittest discover -s tests -v
```

### 2. Verify Exact WLS Fitting of the 20-AA Reference (Table S2) and CATH Surface RSA Baselines (Fig. 4, Table S5a)

Reproduce `bgref/zero_burial_20aa.csv` directly from the bundled CATH v4.3 empirical burial histogram (`4,138,599` residues across `26,205` domains):

```bash
python scripts/fit_zero_burial_cath.py \
  --from-bins data/00_reference_distributions/cath_empirical_burial_bins.csv \
  --verify bgref/zero_burial_20aa.csv
```

Reproduce the direct full-atom CATH surface RSA reference distributions (`26,203` domains; `4,120,765` residues; $\mathrm{RSA} \ge 0.5\text{--}0.9$):

```bash
python scripts/fit_cath_rsa_surface.py \
  --from-bins data/00_reference_distributions/cath_train_rsa_bins.csv \
  --verify data/00_reference_distributions/cath_rsa_reference_20aa.csv
```

To re-extract contact counts or full-atom RSA histograms from scratch using downloaded CATH v4.3 S40 PDB files:

```bash
python scripts/fit_zero_burial_cath.py \
  --pdb-dir /path/to/cath_s40_pdbs \
  --split-file splits/cath_s40_train_ids.txt \
  --output zero_burial_recomputed.csv

python scripts/fit_cath_rsa_surface.py \
  --pdb-dir /path/to/cath_s40_pdbs \
  --split-file splits/cath_s40_train_ids.txt \
  --output cath_rsa_recomputed.csv
```

### 3. Verify All Manuscript Benchmark Summaries (Tables S3--S5)

```bash
python scripts/verify_manuscript_tables.py
```

---

## Evaluated Core Models (8 Models, 6 Paradigms)

| Model | Paradigm | Checkpoint / Upstream Repo | Scoring Protocol |
| :--- | :--- | :--- | :--- |
| **ESM-2 (650M)** | Sequence pLM | `esm2_t33_650M_UR50D` ([facebookresearch/esm](https://github.com/facebookresearch/esm)) | Masked-marginal $\Delta\ln P$ (summed across sites) |
| **GEMME** | Evolutionary tree / MSA | `GEMME` ([Laine Lab / ProteinGym](https://github.com/OATML-Markslab/ProteinGym)) | Heuristic MSA evolutionary score (natural-log scale) |
| **StructureDCA** | Structure-informed Potts | `StructureDCA` ([3BioCompBio/StructureDCA](https://github.com/3BioCompBio/StructureDCA)) | Contact-regularized Potts $\Delta E$ (unscaled, no RSA reweighting) |
| **ESM-IF1** | Autoregressive inv. folding | `esm_if1_gvp4_t16_142M_UR50` ([facebookresearch/esm](https://github.com/facebookresearch/esm)) | Full-sequence autoregressive $\Delta\ln P$ (WT backbone; multiply length-averaged outputs by $L$) |
| **ProteinMPNN** | Message-passing inv. folding | `v_48_020.pt` ([dauparas/ProteinMPNN](https://github.com/dauparas/ProteinMPNN)) | Full-sequence $\Delta\ln P$ averaged over 8 random orders (multiply length-averaged outputs by $L$) |
| **Pythia** | Local 3D geometric GNN | `pythia-c.pt` + `pythia-p.pt` ([Wublab/Pythia](https://github.com/Wublab/Pythia)) | Equal-weight ensemble masked-marginal $\Delta\ln P$ |
| **ProSST-2048** | Structure-token multimodal pLM | `ProSST-2048` ([ai4protein/ProSST](https://github.com/ai4protein/ProSST)) | Structure-tokenized masked-marginal $\Delta\ln P$ |
| **S3F** | Seq.--struct.--surface fusion | `s3f.pth` ([DeepGraphLearning/S3F](https://github.com/DeepGraphLearning/S3F)) | Official $\mathrm{pLDDT}\ge 70$ (AF2) / `fusion_only` (experimental PDB) |

> **Important scale and baseline notes for upstream scripts**: Some official inverse-folding CLI scripts (notably ProteinMPNN and ESM-IF1 `score_log_likelihoods.py`) report **length-averaged** negative log-likelihoods (`score / L`) by default. Before applying `bgref` at fixed $\alpha = 1.0$, multiply by sequence length $L$ so the score is on the **un-averaged natural log-odds** scale ($\Delta\ln P$). Similarly, disable post-hoc RSA reweighting for StructureDCA when evaluating pure evolutionary/structural log-odds. For the published Dutton et al. (2024) $L=1$ ESM-IF1 baseline (`peptone_esmif_L1` in `data/04_reference_state_comparisons/reference_20aa_vectors.csv`), values follow their official initiator-methionine-adjusted vector (`coeff_esmif.csv`) rather than `coeff_esmif_raw.csv`.

---

## Repository Structure

```text
.
├── bgref/
│   ├── __init__.py
│   ├── __main__.py                  # CLI entry point (`python -m bgref` or `bgref`)
│   ├── core.py                      # Core zero-burial reference correction API
│   └── zero_burial_20aa.csv         # Complete 20-AA reference parameters (Table S2)
├── scripts/
│   ├── fit_zero_burial_cath.py      # Reproducible WLS zero-burial fitting (from bins or PDBs)
│   ├── fit_cath_rsa_surface.py      # Reproducible CATH full-atom RSA surface references (from bins or PDBs)
│   └── verify_manuscript_tables.py  # Automated check of all manuscript benchmark summaries (Tables S3--S5)
├── splits/
│   ├── cath_s40_train_ids.txt       # 26,205 CATH v4.3 S40 training domain IDs
│   └── cath_s40_test_ids.txt        # 3,276 held-out CATH v4.3 S40 test domain IDs
├── data/                            # Curated benchmark summary CSVs (~1.1 MB)
│   ├── 00_reference_distributions/
│   ├── 01_background_bias_audit/
│   ├── 02_megascale_stability_and_epistasis/
│   ├── 03_external_crystal_and_engineering/
│   ├── 04_reference_state_comparisons/
│   └── 05_proteingym_phenotype_divergence/
├── tests/
│   └── test_bgref.py                # Unit and reference-reproduction tests
├── LICENSE                          # MIT License
├── pyproject.toml
└── requirements.txt
```

---

## External Data Sources

Raw protein structures and experimental benchmarks are publicly available from their original authors:

- **CATH v4.3 (S40)**: https://www.cathdb.info/
- **MegaScale**: Tsuboyama et al., *Nature* 2023 (Zenodo `7992926` / StructureDCA curated archive `18955525`)
- **MegaScale-D**: Dieckhaus & Kuhlman, *Protein Science* 2025 (Zenodo `13345274`)
- **S669**: Pancotti et al., *Briefings in Bioinformatics* 2022
- **PTMUL**: Montanucci et al., *BMC Bioinformatics* 2019
- **ProteinGym**: Notin et al., *NeurIPS* 2023 (https://proteingym.org/)
- **MobiDB disorder baseline**: Piovesan et al., *Nucleic Acids Research* 2021; Frellsen et al., *NeurIPS* 2025

---

## Citation

```bibtex
@article{ren2026zeroburial,
  title   = {Zero-burial background calibration improves zero-shot protein stability prediction across modeling paradigms},
  author  = {Ren, Yijie and Chen, Zhenya and Huo, Yi-Xin},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.12.01.770148},
  url     = {https://www.biorxiv.org/content/10.64898/2026.12.01.770148v1}
}
```
