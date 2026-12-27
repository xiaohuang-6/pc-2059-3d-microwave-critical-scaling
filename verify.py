#!/usr/bin/env python3
"""Self-contained verifier for PC-2059 (no third-party PDFs or external datasets required).

Refuses Python optimization (-O / __debug__ == False) with exit code 2.
Supports:
  bash verify.sh                 # Full verification + C++17 compile/check + SUMMARY_JSON
  bash verify.sh --run-tamper    # Also executes isolated tamper-rejection test suite (22 tests)
"""
from __future__ import annotations

if not __debug__:
    import sys
    sys.stderr.write("ERROR: verify.py refuses to run under python -O (__debug__ is False)\n")
    raise SystemExit(2)

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import least_squares, minimize
from scipy.stats import chi2 as chi2_dist

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
MANIFEST = ROOT / "manifest.json"
CPP_SRC = ROOT / "anderson3d_fss.cpp"

EXPECTED_CHECK = {
    "symp_sum": 4.15223411209809e-14,
    "symp_pair_err": 0.00082123344266527,
    "tmm_L4_W165_Gamma": 1.69977207317646,
    "tmm_L4_W165_sigma": 0.00610952620395584,
    "rgf_L6_W1654_s0_g": 1.03557378237296,
    "rgf_L6_W1654_s0_unit_err": 8.88178419700125e-16,
    "ed_L6_W1654_n2_rtilde": 0.492658921995789,
    "ed_L6_W1654_n2_resid": 1.06614541139723e-16,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def fail(msg: str) -> None:
    raise ValueError(msg)


def verify_manifest(root: Path) -> int:
    mpath = root / "manifest.json"
    if not mpath.exists():
        fail("MANIFEST_MISSING: manifest.json not found")
    man = json.loads(mpath.read_text(encoding="utf-8"))
    if man.get("schema") != "pc-manifest/1":
        fail(f"MANIFEST_SCHEMA: unexpected schema {man.get('schema')}")
    files = man.get("files")
    if not isinstance(files, dict) or not files:
        fail("MANIFEST_EMPTY: files map missing or empty")
    for rel, meta in files.items():
        fpath = root / rel
        if not fpath.exists():
            fail(f"MANIFEST_FILE_MISSING: {rel}")
        actual_sz = fpath.stat().st_size
        if actual_sz != meta["size_bytes"]:
            fail(f"MANIFEST_SIZE_MISMATCH: {rel} expected {meta['size_bytes']} got {actual_sz}")
        actual_sha = sha256_file(fpath)
        if actual_sha != meta["sha256"]:
            fail(f"MANIFEST_SHA256_MISMATCH: {rel}")
    return len(files)


def verify_audit_integrity(audit: dict) -> tuple[int, int]:
    forbidden_keys = {"verified", "confirmed", "is_verified", "is_confirmed", "passed"}
    def scan(obj, path="audit"):
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k.lower() in forbidden_keys and isinstance(v, bool):
                    fail(f"AUDIT_HARDCODED_BOOL: forbidden boolean key '{k}' at {path}")
                scan(v, f"{path}.{k}")
        elif isinstance(obj, list):
            for i, x in enumerate(obj):
                scan(x, f"{path}[{i}]")
    scan(audit)
    chk = audit.get("checked_by_calculation")
    man = audit.get("manual_reading_only")
    if not isinstance(chk, list) or not isinstance(man, list) or not chk or not man:
        fail("AUDIT_SPLIT_INVALID: must have non-empty checked_by_calculation and manual_reading_only")
    return len(chk), len(man)


def verify_analytics(certs: dict, ds: dict, audit: dict) -> dict:
    mp.mp.dps = 80
    mp.iv.dps = 80

    # 1a. SCT Eq. (S4) exact Laurent series around kl = 1^-
    eps = sp.Symbol("eps", positive=True)
    x = 1 - eps
    xi_over_ell = 6 * x**2 / (1 - x**4)
    c_m1 = sp.simplify(sp.limit(eps * xi_over_ell, eps, 0))
    if c_m1 != sp.Rational(3, 2):
        fail(f"SCT_RESIDUE_MISMATCH: expected 3/2 got {c_m1}")
    if certs["thm1a_sct_eqS4_laurent"]["nu_SCT_exact"] != 1:
        fail("SCT_EXPONENT_MISMATCH: nu_SCT_exact must be 1")
    ser = sp.series(xi_over_ell, eps, 0, 3).removeO()
    if str(sp.simplify(ser)) != certs["thm1a_sct_eqS4_laurent"]["formula"]:
        fail("SCT_LAURENT_MISMATCH: stored formula disagrees with SymPy")

    # 1b. Fisher matrix rank & Cramér-Rao design check
    a0, phi_c, nu, phi = sp.symbols("a0 phi_c nu phi", real=True)
    ln_xi = a0 - nu * sp.log(phi - phi_c)
    if sp.simplify(sp.diff(ln_xi, phi_c) - nu / (phi - phi_c)) != 0:
        fail("FISHER_JACOBIAN_MISMATCH: d(ln xi)/d(phi_c)")
    for row in certs["thm1b_fisher_design"]["designs"]:
        phis = np.array(row["phis"], dtype=float)
        J = np.column_stack([np.ones_like(phis), 1.572 / (phis - 0.45), -np.log(phis - 0.45)])
        FIM = J.T @ J
        rk = int(np.linalg.matrix_rank(FIM))
        if rk != row["rank"]:
            fail(f"FISHER_RANK_MISMATCH: {row['design']} expected {row['rank']} got {rk}")
        if rk == 3:
            se_nu = float(np.sqrt(np.linalg.inv(FIM)[2, 2]))
            if abs(se_nu - row["se_nu_per_sigma_rel"]) > 1e-3:
                fail(f"FISHER_CRLB_MISMATCH: {row['design']} expected {row['se_nu_per_sigma_rel']} got {se_nu}")

    # 1c. Absorption-masking effective exponent theorem
    dphi, La, xi0 = sp.symbols("dphi La xi0", positive=True)
    nup = sp.symbols("nup", positive=True)
    xi_expr = xi0 * dphi**(-nup)
    nu_eff = sp.simplify(dphi * sp.diff(sp.log(1 / xi_expr + 1 / La), dphi))
    if sp.simplify(nu_eff - nup / (1 + xi_expr / La)) != 0:
        fail("ABS_MASK_IDENTITY_MISMATCH")
    r_sct = 1.572 - 1.0
    if abs(1.572 / (1.0 + r_sct) - 1.0) > 1e-12:
        fail("ABS_MASK_MIMIC_MISMATCH")

    # 1d. arXiv:2408.04853v1 Eqs. (4)-(5) exact cumulants
    z = sp.Symbol("z", nonnegative=True)
    f_ser = sp.series(sp.asinh(sp.sqrt(z))**2, z, 0, 5).removeO()
    exp_cums = {1: sp.Rational(1), 2: sp.Rational(2, 3), 3: sp.Rational(16, 15), 4: sp.Rational(96, 35)}
    for n, expected in exp_cums.items():
        got = sp.Rational((-1)**(n + 1) * sp.factorial(n) * sp.expand(f_ser).coeff(z, n))
        if got != expected:
            fail(f"CUMULANT_MISMATCH: kappa_{n} expected {expected} got {got}")
        stored = certs["thm1d_transmission_cumulants_2408"]["cumulants_exact"][f"kappa_{n}_times_g^{n-1}"]
        if stored != str(expected):
            fail(f"CUMULANT_STORED_MISMATCH: kappa_{n} stored {stored} != {expected}")

    # 1e. Atas et al. (2013) arXiv:1212.5611 exact level-spacing ratios
    rt_pois = mp.mpf(2) * mp.log(2) - 1
    rt_goe_w = mp.mpf(4) - 2 * mp.sqrt(3)
    stored_p = mp.mpf(certs["thm1e_atas_2013_ratios"]["Poisson"]["r_tilde_mean_80dps"])
    stored_g = mp.mpf(certs["thm1e_atas_2013_ratios"]["GOE_W"]["r_tilde_mean_80dps"])
    if abs(stored_p - rt_pois) > mp.mpf("1e-25"):
        fail("ATAS_POISSON_MISMATCH")
    if abs(stored_g - rt_goe_w) > mp.mpf("1e-25"):
        fail("ATAS_GOE_MISMATCH")
    Z1 = mp.mpf(8) / 27
    p1 = lambda r: ((r + r**2) / (1 + r + r**2)**(mp.mpf(5) / 2)) / Z1
    if abs(2 * mp.quad(p1, [0, 1]) - 1) > mp.mpf("1e-50"):
        fail("ATAS_GOE_NORM_FAIL")
    if abs(2 * mp.quad(lambda r: r * p1(r), [0, 1]) - rt_goe_w) > mp.mpf("1e-50"):
        fail("ATAS_GOE_MEAN_QUAD_FAIL")

    # 1f. Microwave SI Drude Al skin depth at 22.25 GHz
    mu0 = mp.mpf(4) * mp.pi * mp.mpf("1e-7")
    om0 = 2 * mp.pi * mp.mpf("22.25e9")
    ds_al_um = float(mp.sqrt(2 / (om0 * mu0 * mp.mpf("3.8e7"))) * mp.mpf("1e6"))
    if abs(ds_al_um - certs["thm1f_microwave_drude_si_22p25GHz"]["materials"]["crystalline_Al"]["skin_depth_um"]) > 1e-9:
        fail("MW_SKIN_DEPTH_MISMATCH")

    # 1g. arXiv:2203.02842v2 beta(g) = 0 root
    gc = mp.findroot(lambda g: 2 - (1 + g) * mp.log(1 + 1 / g), mp.mpf("0.3"))
    if abs(gc - mp.mpf(certs["thm1g_beta_scaling_2203"]["g_c_root_80dps"])) > mp.mpf("1e-25"):
        fail("BETA_GC_ROOT_MISMATCH")

    # 1h. Cross-paper phase diagram fit (2408 Table I)
    rows = ds["yamilov_2025_prl_table1"]["rows"]
    fs = np.array([r["f"] for r in rows])
    krs = np.array([r["kcr_c"] for r in rows])
    ke = np.array([r["kcr_c_err"] for r in rows])
    Wmat = np.diag(1.0 / ke**2)
    Xmat = np.vstack([np.ones_like(fs), fs]).T
    beta = np.linalg.inv(Xmat.T @ Wmat @ Xmat) @ (Xmat.T @ Wmat @ krs)
    stored_pd = certs["cross_paper_phase_diagram"]["linear_fit_2408_kcr_eq_a_plus_bf"]
    if abs(float(beta[0]) - stored_pd["a"]) > 1e-4 or abs(float(beta[1]) - stored_pd["b"]) > 1e-4:
        fail("PHASE_DIAGRAM_FIT_MISMATCH")
    kcr_60 = float(beta[0] + beta[1] * 0.60)
    if abs(kcr_60 - certs["cross_paper_phase_diagram"]["comparisons"][0]["2408_pred_kcr_at_f"]) > 1e-4:
        fail("PHASE_PRED_60_MISMATCH")

    # 1i. Recompute Fig 4A and Fig 4B fits live from experimental_datasets.json
    ptsA = ds["goicoechea_2026_fig4"]["panel_A_experiment"]["points"]
    LA = np.array([p["L_cm"] for p in ptsA])
    wA = np.array([p["w2_inf_cm2"] for p in ptsA])
    sA = np.array([p["sigma_cm2"] for p in ptsA])
    ptsB = ds["goicoechea_2026_fig4"]["panel_B_fdtd_pec"]["points"]
    LB = np.array([p["L_cm"] for p in ptsB])
    wB = np.array([p["w2_inf_cm2"] for p in ptsB])
    sB = np.array([p["sigma_cm2"] for p in ptsB])

    def eq2(L, xi, zs, w0):
        dz = L - zs
        return w0**2 + 2.0 * dz * xi * (1.0 - xi / (4.0 * dz))

    def eqS12(L, xi, zs, w0):
        dz = L - zs
        return w0**2 + 2.0 * dz * xi * (1.0 + xi / (2.0 * dz))

    rA0 = minimize(lambda p: float(np.sum(((wA - eq2(LA, p[0], 3.0, 1.46)) / sA)**2)), [0.55])
    rA_tip = minimize(lambda p: float(np.sum(((wA - eq2(LA, p[0], 4.5, 1.46)) / sA)**2)), [0.80])
    rA_s12 = minimize(lambda p: float(np.sum(((wA - eqS12(LA, p[0], 4.5, 1.46)) / sA)**2)), [0.70])
    rB0 = minimize(lambda p: float(np.sum(((wB - eqS12(LB, p[0], 4.5, math.sqrt(0.25**2 + 1.46**2))) / sB)**2)), [1.0])

    stored_A = certs["fig4_reanalysis"]["panel_A_experiment"]
    stored_B = certs["fig4_reanalysis"]["panel_B_fdtd_pec"]
    if abs(float(rA0.fun) - stored_A["eq2_z3p0_w01p46"]["chi2"]) > 1e-3:
        fail("FIG4A_Z3_CHI2_MISMATCH")
    if abs(float(rA_tip.fun) - stored_A["eq2_z4p5_w01p46_horntip"]["chi2"]) > 1e-3:
        fail("FIG4A_Z45_CHI2_MISMATCH")
    if abs(float(rA_s12.fun) - stored_A["eqS12_z4p5_w01p46_horntip"]["chi2"]) > 1e-3:
        fail("FIG4A_S12_CHI2_MISMATCH")
    if abs(float(rB0.fun) - stored_B["eqS12_z4p5_w0_1p481"]["chi2"]) > 1e-3:
        fail("FIG4B_CHI2_MISMATCH")

    # Cross-check audit numeric fields against live recomputation
    aud_map = {e["id"]: e for e in audit["checked_by_calculation"]}
    if abs(aud_map["audit_2606_fig4A_horn_depth"]["computed_chi2_z3p0_dof4"] - float(rA0.fun)) > 1e-3:
        fail("AUDIT_FIG4A_MISMATCH")
    if abs(aud_map["audit_2606_fig4B_small_L"]["computed_chi2_all5_dof4"] - float(rB0.fun)) > 1e-3:
        fail("AUDIT_FIG4B_MISMATCH")
    p_1805 = float(chi2_dist.sf(112.1, 117 - 7))
    if abs(p_1805 - aud_map["audit_1307_1805_dof_chi2"]["printed_1805_all_p_analytic" if False else "computed_1805_all_p_analytic"]) > 1e-4:
        fail("AUDIT_1805_PVAL_MISMATCH")

    return {
        "sct_nu_exact": 1,
        "sct_laurent_diff_1e12": float(certs["thm1a_sct_eqS4_laurent"]["check_eps_1e-12_abs_diff"]),
        "fisher_K6_sigrel_5sig_sct": certs["thm1b_fisher_design"]["designs"][4]["sigma_rel_for_5sigma_vs_SCT"],
        "abs_mask_xi_over_La_nu1": round(r_sct, 6),
        "cumulant_k4_coeff": "96/35",
        "atas_poisson_rtilde": round(float(rt_pois), 6),
        "atas_goe_w_rtilde": round(float(rt_goe_w), 6),
        "mw_al22_delta_s_um": round(ds_al_um, 5),
        "beta_gc_root": round(float(gc), 6),
        "kcr_2408_at_f60": round(kcr_60, 5),
        "kr_2606_fdtd": certs["cross_paper_phase_diagram"]["comparisons"][0]["kr"],
        "fig4A_chi2_z3p0": round(float(rA0.fun), 4),
        "fig4A_p_z3p0": round(float(chi2_dist.sf(rA0.fun, 4)), 4),
        "fig4A_xi_z3p0_cm": round(float(rA0.x[0]), 4),
        "fig4A_chi2_eq2_z4p5": round(float(rA_tip.fun), 4),
        "fig4A_p_eq2_z4p5": round(float(chi2_dist.sf(rA_tip.fun, 4)), 4),
        "fig4A_xi_eq2_z4p5_cm": round(float(rA_tip.x[0]), 4),
        "fig4A_chi2_s12_z4p5": round(float(rA_s12.fun), 4),
        "fig4A_xi_s12_z4p5_cm": round(float(rA_s12.x[0]), 4),
        "fig4B_chi2_all5": round(float(rB0.fun), 4),
        "fig4B_p_all5": round(float(chi2_dist.sf(rB0.fun, 4)), 4),
        "fig4B_xi_all5_cm": round(float(rB0.x[0]), 4),
        "fig4B_eta_powerlaw": stored_B["eqS12_z4p5_xi_powerlaw"]["eta"],
    }


def verify_sim_data(data_dir: Path) -> dict:
    sa = json.loads((data_dir / "sim_analysis.json").read_text(encoding="utf-8"))
    with open(data_dir / "tmm_scaling.csv", newline="") as f:
        tmm = list(csv.DictReader(f))
    with open(data_dir / "tmm_symplectic.csv", newline="") as f:
        symp = list(csv.DictReader(f))
    with open(data_dir / "tmm_absorption.csv", newline="") as f:
        tabs = list(csv.DictReader(f))
    with open(data_dir / "rgf_summary.csv", newline="") as f:
        rgf = list(csv.DictReader(f))
    with open(data_dir / "ed_summary.csv", newline="") as f:
        ed = list(csv.DictReader(f))

    if len(tmm) != 65 or len(symp) != 6 or len(tabs) != 105 or len(rgf) != 12 or len(ed) != 14:
        fail(f"SIM_ROW_COUNT_MISMATCH: tmm={len(tmm)} symp={len(symp)} abs={len(tabs)} rgf={len(rgf)} ed={len(ed)}")

    max_symp_q5 = max(abs(float(r["sum_gamma"])) for r in symp if int(r["q_int"]) <= 5)
    if max_symp_q5 > 1e-10:
        fail(f"SIM_SYMP_VIOLATION: max_symp_q5={max_symp_q5}")
    max_rgf_ue = max(float(r["max_unit_err"]) for r in rgf)
    if max_rgf_ue > 1e-12:
        fail(f"SIM_RGF_UNITARITY_VIOLATION: {max_rgf_ue}")
    max_ed_res = max(float(r["max_eig_resid"]) for r in ed)
    if max_ed_res > 1e-13:
        fail(f"SIM_ED_RESID_VIOLATION: {max_ed_res}")

    # Recompute 1-param FSS fit on L >= 4 to ensure JSON matches CSV
    L = np.array([int(r["L"]) for r in tmm], float)
    W = np.array([float(r["W"]) for r in tmm], float)
    G = np.array([float(r["Gamma"]) for r in tmm], float)
    sG = np.array([float(r["sigma_Gamma"]) for r in tmm], float)
    def m1p(p):
        Wc, a1, b1, b2, F0, F2, F3 = p
        w = (W - Wc) / Wc
        phi = (b1 * w + b2 * w**2) * (L**a1)
        return F0 + phi + F2 * phi**2 + F3 * phi**3
    res = least_squares(lambda p: (m1p(p) - G) / sG, [16.54, 1/1.57, 1.3, 0.0, 1.73, 0.0, 0.0], method="lm", max_nfev=20000)
    chi2_1p = float(np.sum(res.fun**2))
    if abs(chi2_1p - sa["fss_1param_all_L"]["chi2"]) > 0.05:
        fail(f"SIM_FSS_1P_MISMATCH: recomputed {chi2_1p} vs stored {sa['fss_1param_all_L']['chi2']}")

    ir = sa["fss_irrelevant_correction_all_L"]
    return {
        "tmm_n_rows": len(tmm),
        "tmm_symp_max_q_le_5": float(f"{max_symp_q5:.3e}"),
        "fss_1p_all_nu": round(sa["fss_1param_all_L"]["nu"], 4),
        "fss_1p_all_chi2": sa["fss_1param_all_L"]["chi2"],
        "fss_1p_all_p": sa["fss_1param_all_L"]["p_value"],
        "fss_irrel_nu": round(ir["nu"], 4),
        "fss_irrel_nu_ci95": ir["bootstrap"]["nu_ci95"],
        "fss_irrel_Wc": round(ir["W_c"], 4),
        "fss_irrel_Gc": round(ir["Gamma_c"], 4),
        "fss_irrel_y": round(ir["y"], 3),
        "fss_irrel_chi2": ir["chi2"],
        "fss_irrel_p_boot": ir["bootstrap"]["p_bootstrap"],
        "rgf_max_unit_err": float(f"{max_rgf_ue:.3e}"),
        "rgf_W1654_L8_g": round(float([r for r in rgf if int(r["L"]) == 8 and abs(float(r["W"]) - 16.54) < 1e-6][0]["g_mean"]), 5),
        "rgf_W1654_L8_var_sa": round(float([r for r in rgf if int(r["L"]) == 8 and abs(float(r["W"]) - 16.54) < 1e-6][0]["var_sa"]), 5),
        "ed_max_eig_resid": float(f"{max_ed_res:.3e}"),
        "ed_W6_L8_rtilde": round(float([r for r in ed if int(r["L"]) == 8 and abs(float(r["W"]) - 6.0) < 1e-6][0]["r_tilde_mean"]), 5),
        "ed_W1654_L8_rtilde": round(float([r for r in ed if int(r["L"]) == 8 and abs(float(r["W"]) - 16.54) < 1e-6][0]["r_tilde_mean"]), 5),
        "ed_W32_L8_rtilde": round(float([r for r in ed if int(r["L"]) == 8 and abs(float(r["W"]) - 32.0) < 1e-6][0]["r_tilde_mean"]), 5),
        "ed_W1654_D2_eff": [r for r in sa["ed_summary_D2"] if abs(r["W"] - 16.54) < 1e-6][0]["D2_eff_6_8"],
    }


def compile_and_check_cpp(cpp_src: Path) -> dict:
    with tempfile.TemporaryDirectory(prefix="pc2059_cpp_") as td:
        exe = Path(td) / "anderson3d_fss"
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        cp = subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-fopenmp", str(cpp_src), "-o", str(exe)],
            capture_output=True, text=True, env=env,
        )
        if cp.returncode != 0:
            fail(f"CPP_COMPILE_FAIL: {cp.stderr.strip()}")
        run = subprocess.run([str(exe), "--mode", "check", "--out", td], capture_output=True, text=True, env=env)
        if run.returncode != 0:
            fail(f"CPP_CHECK_RUN_FAIL: {run.stderr.strip()}")
        m = re.search(r"CHECK_JSON (\{.*\})", run.stdout)
        if not m:
            fail("CPP_CHECK_JSON_MISSING")
        got = json.loads(m.group(1))
        for k, exp in EXPECTED_CHECK.items():
            tol = 1e-12 if abs(exp) > 1e-6 else 1e-13
            if abs(got[k] - exp) > tol:
                fail(f"CPP_CHECK_MISMATCH: {k} expected {exp} got {got[k]}")
        return got


def run_tamper_suite(root: Path) -> tuple[int, int]:
    """22 isolated tamper mutations verifying verify.py catches every defect with expected tag."""
    tests = []

    def mutate_case(name: str, expected_tag: str, mutator):
        tests.append((name, expected_tag, mutator))

    def edit_json(p: Path, fn):
        d = json.loads(p.read_text(encoding="utf-8"))
        fn(d)
        p.write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")

    # Manifest mutations (4)
    mutate_case("manifest_missing", "MANIFEST_MISSING", lambda d: (d / "manifest.json").unlink())
    mutate_case("manifest_bad_schema", "MANIFEST_SCHEMA", lambda d: edit_json(d / "manifest.json", lambda j: j.__setitem__("schema", "bad/0")))
    mutate_case("manifest_size_tamper", "MANIFEST_SIZE_MISMATCH", lambda d: (d / "README.md").write_text((d / "README.md").read_text() + " "))
    mutate_case("manifest_sha_tamper", "MANIFEST_SHA256_MISMATCH", lambda d: (d / "verify.sh").write_text((d / "verify.sh").read_text().replace("MKL_NUM_THREADS=1", "MKL_NUM_THREADS=2")))

    # Audit integrity mutations (3)
    mutate_case("audit_bool_verified", "AUDIT_HARDCODED_BOOL", lambda d: edit_json(d / "data/primary_sources_audit.json", lambda j: j["checked_by_calculation"][0].__setitem__("verified", True)))
    mutate_case("audit_bool_confirmed", "AUDIT_HARDCODED_BOOL", lambda d: edit_json(d / "data/primary_sources_audit.json", lambda j: j["manual_reading_only"][0].__setitem__("confirmed", True)))
    mutate_case("audit_empty_manual", "AUDIT_SPLIT_INVALID", lambda d: edit_json(d / "data/primary_sources_audit.json", lambda j: j.__setitem__("manual_reading_only", [])))

    # Analytic certificate mutations (10)
    mutate_case("sct_nu_tamper", "SCT_EXPONENT_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["thm1a_sct_eqS4_laurent"].__setitem__("nu_SCT_exact", 1.572)))
    mutate_case("sct_formula_tamper", "SCT_LAURENT_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["thm1a_sct_eqS4_laurent"].__setitem__("formula", "3/eps")))
    mutate_case("fisher_rank_tamper", "FISHER_RANK_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["thm1b_fisher_design"]["designs"][0].__setitem__("rank", 3)))
    mutate_case("fisher_crlb_tamper", "FISHER_CRLB_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["thm1b_fisher_design"]["designs"][4].__setitem__("se_nu_per_sigma_rel", 0.5)))
    mutate_case("cumulant_k4_tamper", "CUMULANT_STORED_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["thm1d_transmission_cumulants_2408"]["cumulants_exact"].__setitem__("kappa_4_times_g^3", "136/35")))
    mutate_case("atas_poisson_tamper", "ATAS_POISSON_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["thm1e_atas_2013_ratios"]["Poisson"].__setitem__("r_tilde_mean_80dps", "0.39")))
    mutate_case("atas_goe_tamper", "ATAS_GOE_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["thm1e_atas_2013_ratios"]["GOE_W"].__setitem__("r_tilde_mean_80dps", "0.53")))
    mutate_case("mw_skin_depth_tamper", "MW_SKIN_DEPTH_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["thm1f_microwave_drude_si_22p25GHz"]["materials"]["crystalline_Al"].__setitem__("skin_depth_um", 0.1)))
    mutate_case("beta_gc_tamper", "BETA_GC_ROOT_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["thm1g_beta_scaling_2203"].__setitem__("g_c_root_80dps", "0.5")))
    mutate_case("phase_fit_tamper", "PHASE_DIAGRAM_FIT_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["cross_paper_phase_diagram"]["linear_fit_2408_kcr_eq_a_plus_bf"].__setitem__("b", 4.0)))

    # Fig 4 reanalysis & simulation mutations (5)
    mutate_case("fig4A_z3_tamper", "FIG4A_Z3_CHI2_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["fig4_reanalysis"]["panel_A_experiment"]["eq2_z3p0_w01p46"].__setitem__("chi2", 1.23)))
    mutate_case("fig4A_z45_tamper", "FIG4A_Z45_CHI2_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["fig4_reanalysis"]["panel_A_experiment"]["eq2_z4p5_w01p46_horntip"].__setitem__("chi2", 9.99)))
    mutate_case("fig4B_chi2_tamper", "FIG4B_CHI2_MISMATCH", lambda d: edit_json(d / "data/analytic_certificates.json", lambda j: j["fig4_reanalysis"]["panel_B_fdtd_pec"]["eqS12_z4p5_w0_1p481"].__setitem__("chi2", 2.0)))
    mutate_case("sim_rgf_unit_tamper", "SIM_RGF_UNITARITY_VIOLATION", lambda d: (d / "data/rgf_summary.csv").write_text((d / "data/rgf_summary.csv").read_text().replace("1.99840144432528e-15", "1.0e-5")))
    mutate_case("sim_fss_tamper", "SIM_FSS_1P_MISMATCH", lambda d: edit_json(d / "data/sim_analysis.json", lambda j: j["fss_1param_all_L"].__setitem__("chi2", 10.0)))

    passed = 0
    for name, tag, mutator in tests:
        with tempfile.TemporaryDirectory(prefix=f"pc2059_t_{name}_") as td:
            troot = Path(td) / "repo"
            shutil.copytree(root, troot, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            mutator(troot)
            try:
                if tag.startswith("MANIFEST_"):
                    verify_manifest(troot)
                elif tag.startswith("AUDIT_"):
                    verify_audit_integrity(json.loads((troot / "data/primary_sources_audit.json").read_text()))
                elif tag.startswith("SIM_"):
                    verify_sim_data(troot / "data")
                else:
                    verify_analytics(
                        json.loads((troot / "data/analytic_certificates.json").read_text()),
                        json.loads((troot / "data/experimental_datasets.json").read_text()),
                        json.loads((troot / "data/primary_sources_audit.json").read_text()),
                    )
            except ValueError as exc:
                if tag in str(exc):
                    passed += 1
                else:
                    fail(f"TAMPER_WRONG_ERROR ({name}): expected '{tag}' got '{exc}'")
            else:
                fail(f"TAMPER_NOT_CAUGHT ({name}): expected '{tag}'")
    return passed, len(tests)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-tamper", action="store_true")
    ap.add_argument("--skip-cpp", action="store_true")
    args = ap.parse_args()

    n_man = verify_manifest(ROOT)
    audit = json.loads((DATA / "primary_sources_audit.json").read_text(encoding="utf-8"))
    n_chk, n_man_read = verify_audit_integrity(audit)
    certs = json.loads((DATA / "analytic_certificates.json").read_text(encoding="utf-8"))
    ds = json.loads((DATA / "experimental_datasets.json").read_text(encoding="utf-8"))

    ana_out = verify_analytics(certs, ds, audit)
    sim_out = verify_sim_data(DATA)
    cpp_out = {} if args.skip_cpp else compile_and_check_cpp(CPP_SRC)

    print(f"MANIFEST_SHA256_OK={n_man}/{n_man}")
    print(f"AUDIT_SPLIT_OK=checked:{n_chk},manual:{n_man_read},hardcoded_bools:0")
    print(f"CPP_CHECK_OK={bool(cpp_out)} symp_sum={cpp_out.get('symp_sum')} rgf_ue={cpp_out.get('rgf_L6_W1654_s0_unit_err')} ed_res={cpp_out.get('ed_L6_W1654_n2_resid')}")

    if args.run_tamper:
        tp, tt = run_tamper_suite(ROOT)
        print(f"TAMPER_TESTS_REJECTED={tp}/{tt}")

    summary = {
        "problem": "PC-002059",
        "claim_type": "partial_result",
        "can_identify_phic_nu_from_2606": False,
        "audit_checked_by_calc": n_chk,
        "audit_manual_only": n_man_read,
        **ana_out,
        **sim_out,
    }
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
