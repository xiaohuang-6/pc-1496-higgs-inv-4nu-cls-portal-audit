#!/usr/bin/env python3
"""Independent verification suite for PC-1496 (invisible decays of the 125 GeV Higgs boson).

Checks:
  1. Refuses optimized Python (-O / -OO / PYTHONOPTIMIZE=1).
  2. Verifies SHA-256 manifest.json (when --check-manifest).
  3. Live-recompiles and replays cpp/higgs_4nu.cpp (when --run-cpp).
  4. Independently re-verifies Theorems 1, 2, 3, and 4 via SymPy + 80-dps Arb/mpmath.
"""
from __future__ import annotations

if not __debug__:
    raise SystemExit("Optimized Python (-O / -OO) is refused.")

import argparse
import hashlib
import json
import math
import subprocess
import tempfile
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80

REPO = Path(__file__).resolve().parent


def verify_manifest(repo: Path = REPO) -> int:
    mp_path = repo / "manifest.json"
    if not mp_path.is_file():
        raise ValueError("MANIFEST_MISSING")
    m = json.loads(mp_path.read_text(encoding="utf-8"))
    if m.get("schema") != "pc-manifest/1" or m.get("problem") != "PC-001496":
        raise ValueError("MANIFEST_SCHEMA_MISMATCH")
    files = m["files"]
    present = {
        str(p.relative_to(repo))
        for p in repo.rglob("*")
        if p.is_file() and ".git" not in p.parts and p.name != "manifest.json"
        and p.suffix != ".pyc" and "__pycache__" not in p.parts
    }
    if present != set(files.keys()):
        raise ValueError(f"MANIFEST_FILE_SET_MISMATCH: extra={sorted(present - set(files))} missing={sorted(set(files) - present)}")
    for rel, meta in sorted(files.items()):
        raw = (repo / rel).read_bytes()
        if len(raw) != meta["bytes"]:
            raise ValueError(f"MANIFEST_SIZE_MISMATCH: {rel}")
        if hashlib.sha256(raw).hexdigest() != meta["sha256"]:
            raise ValueError(f"MANIFEST_SHA256_MISMATCH: {rel}")
    return len(files)


def _compare_nested(live, ref, path: str = "", rtol: float = 1e-9, atol: float = 1e-18) -> None:
    if isinstance(ref, dict):
        if not isinstance(live, dict) or set(live.keys()) != set(ref.keys()):
            raise ValueError(f"CPP_KEYS_MISMATCH at {path}")
        for k in ref:
            _compare_nested(live[k], ref[k], f"{path}.{k}", rtol=rtol, atol=atol)
    elif isinstance(ref, list):
        if not isinstance(live, list) or len(live) != len(ref):
            raise ValueError(f"CPP_LIST_MISMATCH at {path}")
        for i, (lv, rv) in enumerate(zip(live, ref)):
            _compare_nested(lv, rv, f"{path}[{i}]", rtol=rtol, atol=atol)
    elif isinstance(ref, (int, float)) and not isinstance(ref, bool):
        if not isinstance(live, (int, float)) or isinstance(live, bool):
            raise ValueError(f"CPP_TYPE_MISMATCH at {path}")
        if not math.isclose(float(live), float(ref), rel_tol=rtol, abs_tol=atol):
            raise ValueError(f"CPP_VALUE_MISMATCH at {path}: live={live} ref={ref}")
    elif live != ref:
        raise ValueError(f"CPP_EXACT_MISMATCH at {path}: live={live} ref={ref}")


def run_cpp_live_check(repo: Path, cpp_data: dict) -> bool:
    src = repo / "cpp" / "higgs_4nu.cpp"
    if not src.is_file():
        raise ValueError("CPP_SOURCE_MISSING")
    p = cpp_data["params"]
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "higgs_4nu"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(src), "-o", str(exe)],
            check=True,
        )
        proc = subprocess.run(
            [
                str(exe),
                "--mH", str(p["mH"]),
                "--mZ", str(p["mZ"]),
                "--GZ", str(p["GZ"]),
                "--GF", str(p["GF"]),
                "--GH", str(p["GH_sm"]),
                "--ngl", str(p["n_gl"]),
                "--nmc", str(p["n_mc"]),
            ],
            check=True, capture_output=True, text=True,
        )
        live = json.loads(proc.stdout)
    _compare_nested(live, cpp_data)
    return True


def _norm_cdf(z: mp.mpf) -> mp.mpf:
    return mp.mpf("0.5") * (1 + mp.erf(z / mp.sqrt(2)))


def _norm_ppf(p: mp.mpf) -> mp.mpf:
    return mp.sqrt(2) * mp.erfinv(2 * p - 1)


def _check_close(got: float, exp: float, rel: float, tag: str) -> None:
    if not math.isclose(got, exp, rel_tol=rel, abs_tol=1e-18):
        raise ValueError(f"{tag}: got={got} exp={exp}")


def run_verification(
    certs: dict,
    cpp: dict,
    check_manifest_flag: bool = False,
    run_cpp_live: bool = False,
    repo: Path = REPO,
) -> dict:
    if certs.get("schema") != "pc-1496-certs/1":
        raise ValueError("CERT_SCHEMA_MISMATCH")
    manifest_n = verify_manifest(repo) if check_manifest_flag else 0
    cpp_live = run_cpp_live_check(repo, cpp) if run_cpp_live else False

    inp = certs["inputs"]
    t1 = certs["theorem1"]
    t2 = certs["theorem2"]
    t3 = certs["theorem3"]
    t4 = certs["theorem4"]

    # --- Theorem 1 independent checks ---
    if t1.get("dirac_trace_direct_eq_4s13s24") is not True:
        raise ValueError("T1_DIRAC_TRACE_FLAG")
    if t1.get("pauli_interference_sign_ratios") != [1, 1]:
        raise ValueError("T1_PAULI_SIGN_MISMATCH")
    if t1.get("angular_avg_identity_zero") is not True:
        raise ValueError("T1_ANGULAR_AVG_FLAG")
    if t1.get("delta_zp_identity_zero") is not True:
        raise ValueError("T1_DELTA_ZP_FLAG")

    # Recompute exact symbolic Weyl/Dirac identity on a fresh massless 4-momentum point
    I2, Z2 = sp.eye(2), sp.zeros(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    gam = [
        sp.BlockMatrix([[Z2, I2], [I2, Z2]]).as_explicit(),
        sp.BlockMatrix([[Z2, sx], [-sx, Z2]]).as_explicit(),
        sp.BlockMatrix([[Z2, sy], [-sy, Z2]]).as_explicit(),
        sp.BlockMatrix([[Z2, sz], [-sz, Z2]]).as_explicit(),
    ]
    eta = [1, -1, -1, -1]
    PL = sp.Rational(1, 2) * (sp.eye(4) - sp.I * gam[0] * gam[1] * gam[2] * gam[3])
    dot = lambda a, b: sum(eta[i] * a[i] * b[i] for i in range(4))
    sl = lambda p: sum((eta[i] * p[i] * gam[i] for i in range(4)), sp.zeros(4))
    p1 = [sp.Rational(5), sp.Rational(4), sp.Rational(3), sp.Rational(0)]
    p2 = [sp.Rational(13), sp.Rational(0), sp.Rational(-5), sp.Rational(12)]
    p3 = [sp.Rational(15), sp.Rational(-9), sp.Rational(0), sp.Rational(-12)]
    p4 = [sp.Rational(17), sp.Rational(8), sp.Rational(15), sp.Rational(0)]
    for pv in (p1, p2, p3, p4):
        if dot(pv, pv) != 0:
            raise ValueError("T1_TEST_MOMENTUM_NOT_MASSLESS")
    dir_v = sum(
        eta[mu] * eta[nu]
        * (sl(p1) * gam[mu] * PL * sl(p2) * gam[nu] * PL).trace()
        * (sl(p3) * gam[mu] * PL * sl(p4) * gam[nu] * PL).trace()
        for mu in range(4) for nu in range(4)
    )
    int_v = sum(
        -eta[mu] * eta[nu]
        * (sl(p1) * gam[mu] * PL * sl(p2) * gam[nu] * PL * sl(p3) * gam[mu] * PL * sl(p4) * gam[nu] * PL).trace()
        for mu in range(4) for nu in range(4)
    )
    exp_v = 4 * (2 * dot(p1, p3)) * (2 * dot(p2, p4))
    if sp.simplify(dir_v - exp_v) != 0 or sp.simplify(int_v - exp_v) != 0:
        raise ValueError("T1_DIRAC_TRACE_RECHECK_FAILED")

    # Recompute 80-dps Arb Keung-Marciano BR and RW==CMS identity
    mH = flint.arb(inp["mH_GeV"])
    mZ = flint.arb(inp["mZ_GeV"])
    GZ = flint.arb(inp["GZ_GeV"])
    GF = flint.arb(inp["GF_GeV2"])
    GH = flint.arb(inp["GH_sm_GeV"])
    pi = flint.arb.pi()
    gz3 = 3 * GF * mZ**3 / (12 * flint.arb(2).sqrt() * pi)
    e = mZ / mH
    e2, e3, e4 = e**2, e**3, e**4
    R = (
        3 * (1 - 8*e2 + 20*e4) / (4*e2 - 1).sqrt() * ((3*e2 - 1) / (2*e3)).acos()
        - (1 - e2) / (2*e2) * (2 - 13*e2 + 47*e4)
        - flint.arb("1.5") * (1 - 6*e2 + 4*e4) * e2.log()
    )
    G_km = (GF**2 * mZ**4 * mH / (64 * pi**3)) * R * (gz3 / GZ)
    BR_km = G_km / GH
    # Verify outward-rounded containment
    lo_b = flint.arb(t1["BR_4nu_KM_NWA"]["lo"])
    hi_b = flint.arb(t1["BR_4nu_KM_NWA"]["hi"])
    if not (lo_b <= BR_km.mid() <= hi_b):
        raise ValueError("T1_BR_KM_ARB_INTERVAL_MISS")
    rw_cms_fac = float(((1 + (GZ / mZ)**2)**(-2)).mid())
    _check_close(float(t1["rw_cms_over_fw_exact_factor"]["mid"]), rw_cms_fac, 1e-11, "T1_RW_CMS_FAC")

    # C++17 internal cross-checks
    if cpp["nwa"]["rel_diff"] > 1e-6:
        raise ValueError(f"CPP_NWA_REL_DIFF_TOO_LARGE: {cpp['nwa']['rel_diff']}")
    if cpp["gl_2d_noint"]["fixed_width_conv_rel"] > 1e-5:
        raise ValueError("CPP_GL2D_NOT_CONVERGED")
    # Exact tree-level RW == CMS identity!
    rw_g = cpp["gl_2d_noint"]["running_width_GeV"]
    cm_g = cpp["gl_2d_noint"]["complex_mass_GeV"]
    fw_g = cpp["gl_2d_noint"]["fixed_width_GeV"]
    _check_close(rw_g, cm_g, 1e-9, "CPP_RW_EQ_CMS_EXACT")
    # Note: CM shifts mZ -> mZ_pole = mZ/sqrt(1+gZ^2) (-34 MeV), boosting threshold by ~+0.63%,
    # combined with (1+gZ^2)^(-2) = -0.15% => net ~+0.48% above FW(M_Z).
    if not (1.002 < cm_g / fw_g < 1.008):
        raise ValueError(f"CPP_CMS_OVER_FW_SCALE: {cm_g / fw_g}")
    # Cross-check 4-body Halton and xoshiro no-int against exact 2D GL within 3 sigma MC SE (and < 4%)!
    mc_h = cpp["mc_4body"]["fixed_width_halton"]
    mc_r = cpp["mc_4body"]["fixed_width_xoshiro"]
    mc_cm = cpp["mc_4body"]["complex_mass_xoshiro"]
    if abs(mc_h["gamma_noint_GeV"] - fw_g) > max(3.0 * mc_h["err_noint_GeV"], 0.0) or abs(mc_h["gamma_noint_GeV"] - fw_g) / fw_g > 0.04:
        raise ValueError(f"CPP_HALTON_VS_GL2D: {mc_h['gamma_noint_GeV']} vs {fw_g}")
    if abs(mc_r["gamma_noint_GeV"] - fw_g) > max(3.0 * mc_r["err_noint_GeV"], 0.0) or abs(mc_r["gamma_noint_GeV"] - fw_g) / fw_g > 0.04:
        raise ValueError(f"CPP_XOSHIRO_VS_GL2D: {mc_r['gamma_noint_GeV']} vs {fw_g}")
    if abs(mc_cm["gamma_noint_GeV"] - cm_g) > max(3.0 * mc_cm["err_noint_GeV"], 0.0) or abs(mc_cm["gamma_noint_GeV"] - cm_g) / cm_g > 0.04:
        raise ValueError(f"CPP_CM_MC_VS_GL2D: {mc_cm['gamma_noint_GeV']} vs {cm_g}")
    if mc_h["gamma_int_GeV"] <= 0.0:
        raise ValueError("CPP_PAULI_INT_NOT_POSITIVE")
    _check_close(mc_h["gamma_int_GeV"], mc_r["gamma_int_GeV"], 0.03, "CPP_HALTON_VS_XOSHIRO_INT")
    if float(t1["neutrino_mass_corr_ub"]) > 1e-22:
        raise ValueError("T1_NU_MASS_CORR_INVALID")

    # --- Theorem 2 independent checks ---
    z95 = float(_norm_ppf(mp.mpf("0.975")))
    a_r12 = inp["atlas_2301_r12_comb"]
    c_r12 = inp["cms_2303_r12_comb"]
    _check_close(t2["atlas_2301_cls"]["sigma_eff"], a_r12["exp"] / z95, 1e-6, "T2_ATLAS_SIGMA")
    _check_close(t2["cms_2303_cls"]["sigma_eff"], c_r12["exp"] / z95, 1e-6, "T2_CMS_SIGMA")
    br_hyb = (cm_g + mc_cm["gamma_int_GeV"]) / float(inp["GH_sm_GeV"])
    _check_close(t2["br_sm_4nu_ref"], br_hyb, 1e-9, "T2_SM_FLOOR_REF")
    r0 = t2["comb_rho_scan"][0]
    if r0["rho"] != 0.0:
        raise ValueError("T2_RHO0_FIRST_MISSING")
    s1 = a_r12["exp"] / z95
    s2 = c_r12["exp"] / z95
    w1_exp = s2**2 / (s1**2 + s2**2)
    mu_exp = w1_exp * a_r12["bf"] + (1 - w1_exp) * c_r12["bf"]
    sig_exp = math.sqrt((s1**2 * s2**2) / (s1**2 + s2**2))
    _check_close(r0["mu_comb"], mu_exp, 1e-3, "T2_COMB_MU")
    _check_close(r0["sigma_comb"], sig_exp, 1e-3, "T2_COMB_SIGMA")
    _check_close(r0["Z_vs_0"], mu_exp / sig_exp, 1e-3, "T2_COMB_Z0")
    if r0["ul95_obs"] <= t2["br_sm_4nu_ref"]:
        raise ValueError("T2_UL95_BELOW_SM")
    if t2["sensitivity_gap"]["lumi_mult_stat_only_5sig"] <= 100.0:
        raise ValueError("T2_LUMI_GAP_IMPLAUSIBLE")
    for pt in cpp["relic_scalar_portal"]["points"]:
        if pt["sv_rel_res"] > 1e-6 or not (0.0 < pt["br_inv_relic"] < 1.0):
            raise ValueError(f"CPP_RELIC_POINT_BAD: {pt}")

    # --- Theorem 3 independent checks ---
    if t3.get("sympy_ratios_verified") is not True:
        raise ValueError("T3_SYMPY_FLAG")
    if t3.get("majorana_over_dirac_sigma_ratio") != 2:
        raise ValueError("T3_MAJ_DIR_RATIO")
    v = (flint.arb(2).sqrt() * GF) ** (-flint.arb("0.5"))
    mN = flint.arb(inp["mN_GeV"])
    fN = flint.arb(inp["fN_nuc"])
    gev2_cm2 = flint.arb("1.973269804e-14") ** 2
    for row in t3["curves"]["atlas_2301_obs90"]:
        mD = flint.arb(str(row["mD_GeV"]))
        br = flint.arb(str(row["br_inv"]))
        G_inv = br / (1 - br) * GH
        beta = (1 - 4 * mD**2 / mH**2).sqrt()
        mu = mD * mN / (mD + mN)
        sigS = float((G_inv * 8 * fN**2 * mN**2 * mu**2 / (v**2 * mH**3 * mD**2 * beta) * gev2_cm2).mid())
        sigM = float((G_inv * 16 * fN**2 * mN**2 * mu**2 / (v**2 * mH**5 * beta**3) * gev2_cm2).mid())
        _check_close(float(row["sigma_SI_scalar_cm2"]), sigS, 1e-4, f"T3_SIG_S_{row['mD_GeV']}")
        _check_close(float(row["sigma_SI_majorana_cm2"]), sigM, 1e-4, f"T3_SIG_M_{row['mD_GeV']}")
        _check_close(float(row["sigma_SI_majorana_cm2"]) / float(row["sigma_SI_dirac_cm2"]), 2.0, 1e-4, f"T3_MD_{row['mD_GeV']}")

    # --- Theorem 4 audit checks (recompute dynamic count & flags) ---
    checks = t4["checks"]
    if len(checks) != t4["checked_by_calculation"] or len(checks) < 12:
        raise ValueError("T4_AUDIT_COUNT_MISMATCH")
    n_flag = sum(1 for c in checks if c["discrepancy_flagged"])
    if n_flag != t4["discrepancies_flagged"]:
        raise ValueError("T4_FLAG_COUNT_MISMATCH")
    if len(t4["manual_items"]) != t4["manual_reading_only"]:
        raise ValueError("T4_MANUAL_COUNT_MISMATCH")
    # Independently check A11 rho shift and A8 mH shift
    a8 = next(c for c in checks if c["id"] == "A8")
    yr_09 = inp["yr4_125p09"]["BR_ZZ"] * 0.20000**2
    yr_38 = (inp["yr4_125p30"]["BR_ZZ"] + 0.8 * (inp["yr4_125p40"]["BR_ZZ"] - inp["yr4_125p30"]["BR_ZZ"])) * 0.20000**2
    _check_close(a8["computed"]["shift_pct"], round(100.0 * (yr_38 - yr_09) / yr_09, 3), 1e-4, "T4_A8_SHIFT")

    return {
        "audit_checked_by_calculation": len(checks),
        "audit_discrepancies_flagged": n_flag,
        "audit_manual_reading_only": len(t4["manual_items"]),
        "br_4nu_cm_total": round(br_hyb, 7),
        "br_4nu_fw_noint": round(cpp["gl_2d_noint"]["br_fixed_width_noint"], 7),
        "br_4nu_cm_noint": round(cpp["gl_2d_noint"]["br_complex_mass_noint"], 7),
        "br_4nu_km_nwa": round(float(BR_km.mid()), 7),
        "br_4nu_mH_shift_atlas_vs_cms_pct": a8["computed"]["shift_pct"],
        "comb_rho0_Z_vs_0": r0["Z_vs_0"],
        "comb_rho0_Z_vs_SM": r0["Z_vs_SM_4nu"],
        "comb_rho0_mu": r0["mu_comb"],
        "comb_rho0_sigma": r0["sigma_comb"],
        "comb_rho0_ul95_exp": r0["ul95_exp"],
        "comb_rho0_ul95_obs": r0["ul95_obs"],
        "comb_rho0p5_ul95_obs": t2["comb_rho_scan"][-1]["ul95_obs"],
        "cpp_live_recompiled": cpp_live,
        "gamma_4nu_cm_GeV": float(f"{cm_g + mc_cm['gamma_int_GeV']:.6e}"),
        "gamma_4nu_int_frac": round(mc_cm["gamma_int_GeV"] / cm_g, 5),
        "lumi_mult_stat_only_5sig": t2["sensitivity_gap"]["lumi_mult_stat_only_5sig"],
        "manifest_files_ok": manifest_n,
        "pauli_interference_constructive": True,
        "rw_eq_cms_rel_diff": float(f"{abs(rw_g - cm_g) / cm_g:.3e}"),
        "sigma_SI_scalar_50GeV_90cl_cm2": t3["atlas_90cl_benchmarks"]["scalar_50GeV_cm2"],
        "sigma_SI_vector_0p1GeV_90cl_cm2": t3["atlas_90cl_benchmarks"]["vector_0p1GeV_cm2"],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-manifest", action="store_true")
    ap.add_argument("--run-cpp", action="store_true")
    args = ap.parse_args()
    certs = json.loads((REPO / "data" / "certificates.json").read_text(encoding="utf-8"))
    cpp = json.loads((REPO / "data" / "cpp_results.json").read_text(encoding="utf-8"))
    summary = run_verification(certs, cpp, check_manifest_flag=args.check_manifest, run_cpp_live=args.run_cpp, repo=REPO)
    print("PC-1496 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
