#!/usr/bin/env python3
"""Master CLI entry point reproducing all biometric analyses, tables, and 800-DPI figures."""

from __future__ import annotations

import argparse
import pathlib
import sys
from typing import Optional
import numpy as np
import pandas as pd

from src.generate_manuscript_figures import render_all_figures
from src.ncii_heterosis_and_indices import (
    analyze_trial91_ncii,
    evaluate_pareto_selection_indices,
    project_breeders_equation_regimes,
)
from src.realized_gain_and_trends import (
    evaluate_cross_season_shuttle,
    fit_cohort_wls_trends,
)
from src.reml_mixed_models import (
    fit_stage1_woodbury_reml,
    fit_stage2_heteroscedastic_met,
)


def run_synthetic_solver_verification(seed: int = 20261222) -> None:
    """Self-contained Monte Carlo verification of Stage-1 Woodbury REML & Stage-2 MET solvers."""
    rng = np.random.default_rng(seed)
    # Simulate a 2-replicate 10x10 Alpha-Lattice with 2D row/col spatial trends + 1 outlier
    n_g, n_rep, n_blk = 100, 3, 10
    rows_list = []
    for rep in range(n_rep):
        perm = rng.permutation(n_g)
        for idx, g_id in enumerate(perm):
            r_coord = rep * 10 + (idx // n_blk)
            c_coord = idx % n_blk
            b_id = rep * n_blk + (idx // n_blk)
            rows_list.append((rep, b_id, r_coord, c_coord, g_id))
    df_sim = pd.DataFrame(rows_list, columns=["Rep", "Block", "Row", "Col", "Geno"])

    g_true = rng.normal(0.0, 45.0, size=n_g)
    b_true = rng.normal(0.0, 22.0, size=n_rep * n_blk)
    r_true = rng.normal(0.0, 15.0, size=n_rep * 10)
    c_true = rng.normal(0.0, 12.0, size=n_blk)
    err = rng.normal(0.0, 25.0, size=len(df_sim))
    y_sim = (
        650.0
        + g_true[df_sim["Geno"].values]
        + b_true[df_sim["Block"].values]
        + r_true[df_sim["Row"].values]
        + c_true[df_sim["Col"].values]
        + err
    )
    # Inject a severe +6.5 SD recording outlier on plot 0
    y_sim[0] += 320.0

    X_fix = pd.get_dummies(df_sim["Rep"], dtype=float).to_numpy()
    Z_g = pd.get_dummies(df_sim["Geno"], dtype=float).to_numpy()
    Z_b = pd.get_dummies(df_sim["Block"], dtype=float).to_numpy()
    Z_r = pd.get_dummies(df_sim["Row"], dtype=float).to_numpy()
    Z_c = pd.get_dummies(df_sim["Col"], dtype=float).to_numpy()

    s1_res = fit_stage1_woodbury_reml(
        y=y_sim,
        X_fixed=X_fix,
        Z_geno=Z_g,
        Z_random_list=[Z_b, Z_r, Z_c],
        random_names=["Var_Block", "Var_Row", "Var_Col"],
        outlier_screen=True,
    )
    r_blue = float(np.corrcoef(g_true[s1_res["active_genotype_mask"]], s1_res["genotype_blues"])[0, 1])
    assert s1_res["n_outliers_masked"] >= 1, "Failed to mask injected Tier-2 outlier"
    assert s1_res["h2_cullis"] > 0.60, f"Unexpectedly low H2_Cullis: {s1_res['h2_cullis']}"
    assert r_blue > 0.80, f"BLUE recovery correlation too low: {r_blue}"

    # Verify Stage-2 heteroscedastic MET solver across 4 simulated environments
    s2_records = []
    e_eff = [-80.0, -20.0, 35.0, 65.0]
    for e_idx, eff in enumerate(e_eff, start=1):
        ge = rng.normal(0.0, 20.0, size=n_g)
        se_i = rng.uniform(14.0, 24.0, size=n_g)
        noise = rng.normal(0.0, se_i)
        for gi in range(n_g):
            s2_records.append({
                "Canonical Genotype": f"G{gi:03d}",
                "Trial No": e_idx,
                "BLUE": 650.0 + eff + g_true[gi] + ge[gi] + noise[gi],
                "SE": se_i[gi],
            })
    s2_res = fit_stage2_heteroscedastic_met(pd.DataFrame(s2_records))
    assert 0.50 < s2_res["h2_cullis_met"] < 0.99
    print(
        f"[PASS] Synthetic solver verification: Stage-1 H2_Cullis={s1_res['h2_cullis']:.3f}, "
        f"Outliers={s1_res['n_outliers_masked']}, BLUE r={r_blue:.3f}; "
        f"Stage-2 MET H2_Cullis={s2_res['h2_cullis_met']:.3f}, GxE/G={s2_res['gxe_to_g_ratio']:.2f}"
    )


def run_empirical_audit(
    blues_xlsx: pathlib.Path,
    qc_xlsx: pathlib.Path,
    out_dir: pathlib.Path,
    render_figs: bool = True,
    fig_out_dir: Optional[pathlib.Path] = None,
) -> None:
    """Executes the full empirical 2022-2025 South Asia Sorghum MET audit."""
    out_dir.mkdir(parents=True, exist_ok=True)

    s1 = pd.read_excel(blues_xlsx, sheet_name="Single-Env Stage1 BLUEs", header=3)
    met = pd.read_excel(blues_xlsx, sheet_name="Across-Env MET BLUEs", header=3)
    top_b = pd.read_excel(blues_xlsx, sheet_name="Top Hybrids & Check Benchmarks", header=3)
    s1_var = pd.read_excel(qc_xlsx, sheet_name="Stage1 REML Variance", header=3)
    s1_var = s1_var[pd.to_numeric(s1_var["Trial No"], errors="coerce").notna()].copy()
    s1_var["Trial No"] = s1_var["Trial No"].astype(int)
    env_qc = pd.read_excel(qc_xlsx, sheet_name="Environment & Design QC", header=3)
    env_qc = env_qc[pd.to_numeric(env_qc["Trial No"], errors="coerce").notna()].copy()
    env_qc["Trial No"] = env_qc["Trial No"].astype(int)
    qc_log = pd.read_excel(qc_xlsx, sheet_name="Plot & Metadata QC Log", header=3)
    qc_log = qc_log[qc_log["QC Category"].notna()].copy()
    qc_log = qc_log[~qc_log["QC Category"].astype(str).str.upper().str.contains("TOTAL")].copy()

    s1_c = s1.merge(env_qc[["Trial No", "Season", "MET Network", "Stage-1 Statistical Model"]], on="Trial No", how="left")
    s1_c.columns = [c.replace("\nBLUE", "_BLUE").replace("\nSE", "_SE") for c in s1_c.columns]
    met_c = met.copy()
    met_c.columns = [c.replace("\nBLUE", "_BLUE").replace("\nSE", "_SE") for c in met_c.columns]

    # 1. Table 1: Connected Breeding Network Architecture
    t1_rows = []
    for net_id in ["Net-1", "Net-2", "Net-3"]:
        m_sub = met_c[met_c["MET Network"] == net_id]
        e_sub = env_qc[env_qc["MET Network"] == net_id]
        t1_rows.append({
            "Network_ID": net_id,
            "Environments": int(len(e_sub)),
            "Canonical_Genotypes": int(len(m_sub)),
            "MDP_Genotyped": int((m_sub["Genotyped"].astype(str).str.upper() == "YES").sum()),
            "Check_Cultivars": int((m_sub["Entry Role"] == "Check").sum()),
            "Mean_DTF_d": round(float(m_sub["DTF (d)_BLUE"].mean()), 1),
            "Mean_PH_cm": round(float(m_sub["PH (cm)_BLUE"].mean()), 1),
            "Mean_GrainYld_gPlot": round(float(m_sub["GrainYld (g/plot)_BLUE"].mean()), 1),
            "Mean_StoverYld_gPlot": round(float(m_sub["StoverYld (g/plot)_BLUE"].mean()), 1),
        })
    df_t1 = pd.DataFrame(t1_rows)
    df_t1.to_csv(out_dir / "Table_1_Network_Architecture.csv", index=False)

    # 2. Extended Data Table 1: Itemized Two-Tier QC Actions (n = 201)
    qc_counts = (
        qc_log.groupby("QC Category")
        .size()
        .reset_index(name="Events_Logged")
        .sort_values("Events_Logged", ascending=False)
    )
    qc_counts["Portfolio_Share_Pct"] = (100.0 * qc_counts["Events_Logged"] / qc_counts["Events_Logged"].sum()).round(1)
    qc_counts.to_csv(out_dir / "Extended_Data_Table_1_QC_Summary.csv", index=False)

    # 3. Extended Data Table 2: Cross-Season Shuttle (n = 3,199 common pairs)
    df_shuttle = evaluate_cross_season_shuttle(s1_c, s1_var)
    df_shuttle.to_csv(out_dir / "Extended_Data_Table_2_CrossSeason_Shuttle.csv", index=False)

    # 4. Table 2: Across-Cohort WLS Trends
    df_trends = fit_cohort_wls_trends(met_c, s1_c)
    df_trends.to_csv(out_dir / "Table_2_Cohort_WLS_Trends.csv", index=False)

    # 5. Table 3: 2025 Trial 91 Single-Environment NC-II Analysis
    df_ncii = analyze_trial91_ncii(s1_c)
    df_ncii.to_csv(out_dir / "Table_3_NCII_Heterosis_CombiningAbility.csv", index=False)

    # 6. Extended Data Table 3: Check Benchmarks
    top_b.to_csv(out_dir / "Extended_Data_Table_3_Check_Benchmarks.csv", index=False)

    # 7. Extended Data Table 4 & Suppl. Table S7: Pareto Indices & Breeder's Equation
    df_idx, df_top25 = evaluate_pareto_selection_indices(met_c)
    df_idx.to_csv(out_dir / "Extended_Data_Table_4_Pareto_Indices.csv", index=False)
    df_top25.to_csv(out_dir / "Table_S7_Top25_DualPurpose_Pareto.csv", index=False)

    df_regimes = project_breeders_equation_regimes(cv_g_pct=9.38)
    df_regimes.to_csv(out_dir / "Breeders_Equation_Regimes_R1_R5.csv", index=False)

    print(f"[PASS] Exported all verified empirical CSV tables to {out_dir}")
    print(f"       QC Actions Total = {int(qc_counts['Events_Logged'].sum())} across {len(qc_counts)} categories")
    print(
        f"       Cross-Season Shuttle Unique Common Pairs = "
        f"{int(df_shuttle.groupby('Population')['Common_Genotypes_Total'].first().sum())}"
    )

    if render_figs:
        target_fig_dir = fig_out_dir if fig_out_dir is not None else (out_dir / "figures")
        render_all_figures(blues_xlsx, qc_xlsx, target_fig_dir, tmp_dir=out_dir)


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce South Asia Sorghum MET Genetic Gain Analyses")
    parser.add_argument("--blues-xlsx", type=pathlib.Path, help="Path to Sorghum_SA_MET_2022_2025_BLUEs_Master_v9_EH.xlsx")
    parser.add_argument("--qc-xlsx", type=pathlib.Path, help="Path to Sorghum_SA_MET_2022_2025_QC_and_Diagnostics_v9_EH.xlsx")
    parser.add_argument("--output-dir", type=pathlib.Path, default=pathlib.Path("./results"), help="Directory for CSV tables")
    parser.add_argument("--figure-dir", type=pathlib.Path, default=None, help="Optional directory for 800-DPI JPG figures")
    parser.add_argument("--render-figures", action="store_true", help="Render all 6 standalone 800-DPI JPG figures")
    parser.add_argument("--run-unit-tests-only", action="store_true", help="Run synthetic REML solver verification only")
    args = parser.parse_args()

    run_synthetic_solver_verification()
    if args.run_unit_tests_only:
        return 0

    if not args.blues_xlsx or not args.qc_xlsx:
        print("Error: --blues-xlsx and --qc-xlsx are required unless --run-unit-tests-only is set.", file=sys.stderr)
        return 1

    run_empirical_audit(
        blues_xlsx=args.blues_xlsx,
        qc_xlsx=args.qc_xlsx,
        out_dir=args.output_dir,
        render_figs=args.render_figures,
        fig_out_dir=args.figure_dir,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
