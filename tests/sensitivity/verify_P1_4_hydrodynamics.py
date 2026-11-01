#!/usr/bin/env python3
"""
verify_P1_4_hydrodynamics.py -- Physical Diagnostics for Section 5.1 (P1-4)
==========================================================================
Analyzes the hydrodynamic feedback mechanisms responsible for parametric
inversions in Section 5.1 (Reviewer 4, Comments 4.3 and 4.4):
  1. Fig. 8a: Scour depth reduction at beta = 0 (2.02 mm) vs. beta = 2 (86.80 mm)
     driven by widespread channel deflation and driving shear stress collapse
     (tau_b,max drops from 53.19 Pa to 30.41 Pa, a 42.8% reduction).
  2. Fig. 8b: Scour depth drop at M_ero = 1.0e-3 (7.71 mm) vs. 3.0e-4 (25.25 mm)
     driven by hydrodynamic backwater relaxation (tau_b,max drops from 22.16 Pa
     to 18.33 Pa, a 17.3% reduction).

Author: XBeach Research Team
"""

import os
import sys
import pandas as pd
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CSV_BETA = os.path.join(SCRIPT_DIR, "beta_tc_summary.csv")
CSV_MERO = os.path.join(SCRIPT_DIR, "mero_summary.csv")

def get_row(df_in, mask, label):
    """Retrieve exactly one row matching mask or raise descriptive ValueError."""
    rows = df_in[mask]
    if len(rows) != 1:
        raise ValueError(
            f"Expected exactly one row '{label}' in CSV, found {len(rows)}"
        )
    return rows.iloc[0]


def analyze_beta_feedback():
    """Analyze bed-hardening sensitivity and shear stress collapse for beta=0."""
    if not os.path.isfile(CSV_BETA):
        raise FileNotFoundError(f"Missing required data: {CSV_BETA}")

    df = pd.read_csv(CSV_BETA, comment="#")

    row_b0 = get_row(df, df["beta_tc"] == 0, "beta_tc=0")
    row_b2 = get_row(df, df["beta_tc"] == 2, "beta_tc=2")
    row_b5 = get_row(df, df["beta_tc"] == 5, "beta_tc=5")
    row_b10 = get_row(df, df["beta_tc"] == 10, "beta_tc=10")

    s_b0 = float(row_b0["scour_final_mm"])
    s_b2 = float(row_b2["scour_final_mm"])
    s_b5 = float(row_b5["scour_final_mm"])
    s_b10 = float(row_b10["scour_final_mm"])

    tau_b0 = float(row_b0["taub_max_Pa"])
    tau_b2 = float(row_b2["taub_max_Pa"])

    tau_drop_pct = (tau_b2 - tau_b0) / tau_b2 * 100.0 if tau_b2 > 0 else 0.0

    print("=== Fig. 8a: Bed-Hardening Rate (beta) Diagnostic ===")
    print(f"  beta = 0 : S = {s_b0:.2f} mm, tau_b,max = {tau_b0:.2f} Pa")
    print(f"  beta = 2 : S = {s_b2:.2f} mm, tau_b,max = {tau_b2:.2f} Pa")
    print(f"  beta = 5 : S = {s_b5:.2f} mm, tau_b,max = {float(row_b5['taub_max_Pa']):.2f} Pa")
    print(f"  beta = 10: S = {s_b10:.2f} mm, tau_b,max = {float(row_b10['taub_max_Pa']):.2f} Pa")
    print(f"  Shear stress drop at beta=0 vs beta=2: {tau_drop_pct:.1f}%")
    print("  Mechanism: Without depth-hardening (beta=0), unconstrained erosion occurs")
    print("  along the entire reach, reducing energy slope and collapsing driving stress.\n")

    return {
        "s_b0": s_b0,
        "s_b2": s_b2,
        "tau_b0": tau_b0,
        "tau_b2": tau_b2,
        "tau_drop_pct": tau_drop_pct,
    }


def analyze_mero_backwater():
    """Analyze erodibility sensitivity and backwater relaxation at M_ero=1e-3."""
    if not os.path.isfile(CSV_MERO):
        raise FileNotFoundError(f"Missing required data: {CSV_MERO}")

    df = pd.read_csv(CSV_MERO, comment="#")

    row_m3e5 = get_row(df, np.isclose(df["M_ero_kg_m2_s"], 3.0e-5), "M_ero=3.0e-5")
    row_m1e4 = get_row(df, np.isclose(df["M_ero_kg_m2_s"], 1.0e-4), "M_ero=1.0e-4")
    row_m3e4 = get_row(df, np.isclose(df["M_ero_kg_m2_s"], 3.0e-4), "M_ero=3.0e-4")
    row_m1e3 = get_row(df, np.isclose(df["M_ero_kg_m2_s"], 1.0e-3), "M_ero=1.0e-3")

    s_m3e4 = float(row_m3e4["final_scour_mm"])
    s_m1e3 = float(row_m1e3["final_scour_mm"])

    tau_m3e4 = float(row_m3e4["taub_max_Pa"])
    tau_m1e3 = float(row_m1e3["taub_max_Pa"])

    tau_drop_pct = (tau_m3e4 - tau_m1e3) / tau_m3e4 * 100.0 if tau_m3e4 > 0 else 0.0

    print("=== Fig. 8b: Surface Erodibility (M_ero) Diagnostic ===")
    print(f"  M_ero = 3.0e-5: S = {float(row_m3e5['final_scour_mm']):.2f} mm, tau_b,max = {float(row_m3e5['taub_max_Pa']):.2f} Pa")
    print(f"  M_ero = 1.0e-4: S = {float(row_m1e4['final_scour_mm']):.2f} mm, tau_b,max = {float(row_m1e4['taub_max_Pa']):.2f} Pa")
    print(f"  M_ero = 3.0e-4: S = {s_m3e4:.2f} mm, tau_b,max = {tau_m3e4:.2f} Pa")
    print(f"  M_ero = 1.0e-3: S = {s_m1e3:.2f} mm, tau_b,max = {tau_m1e3:.2f} Pa")
    print(f"  Shear stress drop at M_ero=1.0e-3 vs 3.0e-4: {tau_drop_pct:.1f}%")
    print("  Mechanism: At M_ero=1.0e-3, rapid initial bed deflation deepens the channel,")
    print("  dissipating velocity gradient and dropping tau_b below erosion threshold.\n")

    return {
        "s_m3e4": s_m3e4,
        "s_m1e3": s_m1e3,
        "tau_m3e4": tau_m3e4,
        "tau_m1e3": tau_m1e3,
        "tau_drop_pct": tau_drop_pct,
    }


def main():
    beta = analyze_beta_feedback()
    mero = analyze_mero_backwater()

    failures = []
    checks = [
        ("Fig. 8a scour at beta=0", beta["s_b0"], 2.02),
        ("Fig. 8a scour at beta=2", beta["s_b2"], 86.80),
        ("Fig. 8a tau drop", beta["tau_drop_pct"], 42.8),
("Fig. 8b scour at M_ero=1e-3", mero["s_m1e3"], 7.71),
("Fig. 8b tau drop", mero["tau_drop_pct"], 17.3),
]
    print("--- Formal Quantitative Assertions ---")
    for name, actual, expected in checks:
        ok = np.isclose(actual, expected, rtol=1e-2)
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {actual:.2f} (expected ~{expected})")
        if not ok:
            failures.append(name)

    if failures:
        print(f"VERIFICATION FAILED: {len(failures)} check(s) failed: {failures}")
        return 1
    print("VERIFICATION PASSED: all physical feedback assertions satisfied.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
