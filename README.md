# Spatial Multi-Environment Modeling and Heterotic Selection in Dryland Food–Fodder Sorghum (`sorghum-genetic-gain-met`)

[![License: MIT](https://img.shields.io/badge/License-MIT-teal.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](requirements.txt)

Official open-source biometric and quantitative-genetics software repository accompanying the *Nature Plants* Research Article:

> **Spatial multi-environment modeling and heterotic selection accelerate realized genetic gain in dryland food–fodder sorghum**
> Ephrem Habyarimana et al.
> *International Crops Research Institute for the Semi-Arid Tropics (ICRISAT), Patancheru 502324, Telangana, India.*

## 1. Repository Scope & Quantitative-Genetics Capabilities

This repository provides modular, self-contained Python implementations (requiring only standard scientific Python libraries: `numpy`, `scipy`, `pandas`, `openpyxl`, `matplotlib`, and `Pillow`) for all mixed-model and genetic-gain analyses reported in the study across 60 South Asian and Arabian Peninsula multi-environment trials (2022–2025; 13,898 field plots; 56,533 post-QC plot-trait records; 5,598 canonical genotypes):

1. **`src/reml_mixed_models.py`** — Exact Stage-1 Sherman–Morrison–Woodbury profiled Restricted Maximum Likelihood (REML) and Generalized Least Squares (GLS) estimators for resolvable Alpha-Lattice, two-dimensional (2D) Spatial Row–Column Partially Replicated (P-Rep), Spatial Alpha-Lattice, and Randomized Complete Block Design (RCBD) field layouts; Cullis generalized heritability ($H^2_{\mathrm{Cullis}}$); conditional studentized residual Bonferroni–Holm outlier screening ($|r_{ij}| \ge 3.5$, $P_{\mathrm{Holm}} < 0.05$); and Stage-2 Möhring–Piepho heteroscedastic multi-environment G × E variance decomposition ($w_{ij} = [\sigma^2_{GE} + \mathrm{SE}^2_{ij}]^{-1}$).
2. **`src/realized_gain_and_trends.py`** — Empirical cross-season (*Kharif* rainy $\rightarrow$ *Rabi* post-rainy) shuttle truncation validation ($n = 3,199$ paired test genotypes across four populations), multi-year stage-advancement realized genetic gain (common-check and connected-MET calibration across five pipelines), check-anchored inverse-variance Weighted Least Squares (WLS) across-cohort annual regression slopes, and realized commercial check cultivar superiority ($\Delta G_{\mathrm{comm}}$).
3. **`src/ncii_heterosis_and_indices.py`** — Two-stage precision-weighted Cholesky REML solver for North Carolina Design II (NC-II; $22 \times 20$ parent–hybrid factorial, $n = 156$ hybrids in 2025 Post-rainy Trial 91) partitioning within-trial hybrid genetic variance into apparent female general combining ability ($\sigma^2_{\mathrm{GCA-F}} + \sigma^2_{\mathrm{GCA-F}\times E}$), male general combining ability ($\sigma^2_{\mathrm{GCA-M}} + \sigma^2_{\mathrm{GCA-M}\times E}$), and apparent non-additive specific combining ability ($\sigma^2_{\mathrm{SCA}} + \sigma^2_{\mathrm{SCA}\times E}$) separated from Stage-1 estimation error $\mathrm{diag}(\mathrm{SE}^2_{fm})$; mid-parent, better-parent, and commercial heterosis tests; standardized desired-gain multi-trait Pareto selection indices ($I_{\mathrm{Forage}}, I_{\mathrm{SB}}, I_{\mathrm{DP}}$); and closed-cycle Lush breeder's equation operating regimes (R1–R5).
4. **`src/generate_manuscript_figures.py`** — Reproduces all six standalone 800-DPI publication JPG figures (`Fig_1` through `Fig_6`).
5. **`run_all_analyses.py`** — Command-line master verification pipeline that runs all econometric/biometric modules end-to-end, exports CSV verification tables reproducing Tables 1–3 and Extended Data Tables 1–4, runs self-contained synthetic REML unit verification, and renders all six 800-DPI figures.

## 2. Directory Structure

```text
sorghum-genetic-gain-met/
├── README.md
├── LICENSE
├── CITATION.cff
├── requirements.txt
├── environment.yml
├── run_all_analyses.py
└── src/
    ├── __init__.py
    ├── reml_mixed_models.py
    ├── realized_gain_and_trends.py
    ├── ncii_heterosis_and_indices.py
    └── generate_manuscript_figures.py
```

## 3. System Requirements & Installation

- **Operating System**: Linux, macOS, or Windows (tested on Ubuntu Linux x86_64, Python 3.11)
- **Hardware**: Standard desktop or laptop CPU (no GPU required; full pipeline executes in ~12–20 seconds)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## 4. Reproducing All Manuscript Tables & 800-DPI Figures

Place the two audited ICRISAT master workbooks (`Sorghum_SA_MET_2022_2025_BLUEs_Master_v9_EH.xlsx` and `Sorghum_SA_MET_2022_2025_QC_and_Diagnostics_v9_EH.xlsx`, or the accompanying `Sorghum_Genetic_Gain_Source_Data_and_Suppl_Tables.xlsx`) in a local `./data/` directory and run:

```bash
python3 run_all_analyses.py \
  --blues-xlsx ./data/Sorghum_SA_MET_2022_2025_BLUEs_Master_v9_EH.xlsx \
  --qc-xlsx ./data/Sorghum_SA_MET_2022_2025_QC_and_Diagnostics_v9_EH.xlsx \
  --output-dir ./results \
  --render-figures
```

To verify the Stage-1 Woodbury spatial REML and Stage-2 heteroscedastic mixed-model solvers standalone without external files (synthetic Monte Carlo benchmark), run:

```bash
python3 run_all_analyses.py --run-unit-tests-only
```

## 5. Output Mapping to Manuscript Elements

| Output File in `./results/` | Corresponding Manuscript Element |
| :--- | :--- |
| `Table_1_Network_Architecture.csv` | Table 1 (3 Connected Market-Segment Breeding Networks) |
| `Table_2_Cohort_WLS_Trends.csv` | Table 2 & Supplementary Table S5B (Check-Anchored WLS Slopes) |
| `Table_3_NCII_Heterosis_CombiningAbility.csv` | Table 3 & Supplementary Table S6 (2025 Trial 91 NC-II Analysis) |
| `Extended_Data_Table_1_QC_Summary.csv` | Extended Data Table 1 (201 Itemized Two-Tier QC Actions) |
| `Extended_Data_Table_2_CrossSeason_Shuttle.csv` | Extended Data Table 2 & Supplementary Table S4 (*n* = 3,199 Pairs) |
| `Extended_Data_Table_3_Check_Benchmarks.csv` | Extended Data Table 3 (Realized Commercial Check Superiority) |
| `Extended_Data_Table_4_Pareto_Indices.csv` | Extended Data Table 4 & Supplementary Table S7 (Multi-Trait Indices) |
| `Breeders_Equation_Regimes_R1_R5.csv` | Fig. 6c & Source Data Summary Dashboard (Regimes R1–R5) |
| `figures/Fig_1_*.jpg` – `Fig_6_*.jpg` | Standalone 800-DPI Publication Figures 1–6 |

## 6. License & Citation

Released under the permissive **MIT License** (see `LICENSE`). When using or adapting these solvers, please cite the accompanying *Nature Plants* article and archived Zenodo release (`CITATION.cff`).
