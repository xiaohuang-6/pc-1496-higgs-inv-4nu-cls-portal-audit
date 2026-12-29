#!/usr/bin/env python3
"""Adversarial 41-test tamper suite for PC-1496."""
from __future__ import annotations

import copy
import json
import shutil
import tempfile
from pathlib import Path

import verify as V

REPO = Path(__file__).resolve().parent


def expect_fail(name: str, fn, substr: str) -> None:
    try:
        fn()
    except Exception as exc:
        msg = str(exc)
        if substr not in msg:
            raise AssertionError(f"[{name}] wrong error: expected {substr!r} in {msg!r}")
        print(f"  PASS (rejected): {name} -> {substr}")
        return
    raise AssertionError(f"[{name}] UNEXPECTED PASS (expected {substr!r})")


def main() -> None:
    certs0 = json.loads((REPO / "data" / "certificates.json").read_text(encoding="utf-8"))
    cpp0 = json.loads((REPO / "data" / "cpp_results.json").read_text(encoding="utf-8"))
    nll0 = json.loads((REPO / "data" / "profile_likelihoods.json").read_text(encoding="utf-8"))

    # Baseline sanity pass
    V.run_verification(copy.deepcopy(certs0), copy.deepcopy(cpp0), check_manifest_flag=False, run_cpp_live=False, nll=copy.deepcopy(nll0))

    def mut_cert(path, val):
        c = copy.deepcopy(certs0)
        d = c
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = val
        return lambda: V.run_verification(c, copy.deepcopy(cpp0), nll=copy.deepcopy(nll0))

    def mut_cpp(path, val):
        c = copy.deepcopy(cpp0)
        d = c
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = val
        return lambda: V.run_verification(copy.deepcopy(certs0), c, nll=copy.deepcopy(nll0))

    def mut_nll(path, val):
        n = copy.deepcopy(nll0)
        d = n
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = val
        return lambda: V.run_verification(copy.deepcopy(certs0), copy.deepcopy(cpp0), nll=n)

    def mut_manifest(fn):
        def run():
            with tempfile.TemporaryDirectory() as td:
                dst = Path(td) / "repo"
                shutil.copytree(REPO, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
                fn(dst)
                V.verify_manifest(dst)
        return run

    tests = [
        ("schema_bad", mut_cert(["schema"], "pc-fake/9"), "CERT_SCHEMA_MISMATCH"),
        ("t1_dirac_flag", mut_cert(["theorem1", "dirac_trace_direct_eq_4s13s24"], False), "T1_DIRAC_TRACE_FLAG"),
        ("t1_pauli_sign_flip", mut_cert(["theorem1", "pauli_interference_sign_ratios"], [-1, -1]), "T1_PAULI_SIGN_MISMATCH"),
        ("t1_angular_flag", mut_cert(["theorem1", "angular_avg_identity_zero"], False), "T1_ANGULAR_AVG_FLAG"),
        ("t1_delta_zp_flag", mut_cert(["theorem1", "delta_zp_identity_zero"], False), "T1_DELTA_ZP_FLAG"),
        ("t1_br_km_interval", mut_cert(["theorem1", "BR_4nu_KM_NWA", "hi"], "0.0005"), "T1_BR_KM_ARB_INTERVAL_MISS"),
        ("t1_rw_cms_fac", mut_cert(["theorem1", "rw_cms_over_fw_exact_factor", "mid"], "0.95"), "T1_RW_CMS_FAC"),
        ("t1_nu_mass_corr", mut_cert(["theorem1", "neutrino_mass_corr_ub"], "1e-10"), "T1_NU_MASS_CORR_INVALID"),
        ("cpp_nwa_diff", mut_cpp(["nwa", "rel_diff"], 1e-5), "CPP_NWA_REL_DIFF_TOO_LARGE"),
        ("cpp_gl_conv", mut_cpp(["gl_2d_noint", "fixed_width_conv_rel"], 1e-4), "CPP_GL2D_NOT_CONVERGED"),
        ("cpp_rw_neq_cms", mut_cpp(["gl_2d_noint", "running_width_GeV"], cpp0["gl_2d_noint"]["running_width_GeV"] * 1.01), "CPP_RW_EQ_CMS_EXACT"),
        ("cpp_cms_fw_scale", mut_cpp(["gl_2d_noint", "fixed_width_GeV"], cpp0["gl_2d_noint"]["fixed_width_GeV"] * 1.02), "CPP_CMS_OVER_FW_SCALE"),
        ("cpp_halton_gl", mut_cpp(["mc_4body", "fixed_width_halton", "gamma_noint_GeV"], cpp0["mc_4body"]["fixed_width_halton"]["gamma_noint_GeV"] * 1.05), "CPP_HALTON_VS_GL2D"),
        ("cpp_xoshiro_gl", mut_cpp(["mc_4body", "fixed_width_xoshiro", "gamma_noint_GeV"], cpp0["mc_4body"]["fixed_width_xoshiro"]["gamma_noint_GeV"] * 0.90), "CPP_XOSHIRO_VS_GL2D"),
        ("cpp_pauli_neg", mut_cpp(["mc_4body", "fixed_width_halton", "gamma_int_GeV"], -1e-7), "CPP_PAULI_INT_NOT_POSITIVE"),
        ("t2_atlas_sigma", mut_cert(["theorem2", "atlas_2301_cls", "sigma_eff"], 0.05), "T2_ATLAS_SIGMA"),
        ("t2_cms_sigma", mut_cert(["theorem2", "cms_2303_cls", "sigma_eff"], 0.05), "T2_CMS_SIGMA"),
        ("t2_sm_floor_ref", mut_cert(["theorem2", "br_sm_4nu_ref"], 0.002), "T2_SM_FLOOR_REF"),
        ("t2_comb_mu", mut_cert(["theorem2", "comb_rho_scan", 0, "mu_comb"], 0.02), "T2_COMB_MU"),
        ("t2_comb_z0", mut_cert(["theorem2", "comb_rho_scan", 0, "Z_vs_0"], 5.0), "T2_COMB_Z0"),
        ("t2_lumi_gap", mut_cert(["theorem2", "sensitivity_gap", "lumi_mult_stat_only_5sig"], 10.0), "T2_LUMI_GAP_IMPLAUSIBLE"),
        ("t3_sympy_flag", mut_cert(["theorem3", "sympy_ratios_verified"], False), "T3_SYMPY_FLAG"),
        ("t3_maj_dir_ratio", mut_cert(["theorem3", "majorana_over_dirac_sigma_ratio"], 1), "T3_MAJ_DIR_RATIO"),
        ("t4_audit_count", mut_cert(["theorem4", "checked_by_calculation"], 99), "T4_AUDIT_COUNT_MISMATCH"),
        ("t4_flag_count", mut_cert(["theorem4", "discrepancies_flagged"], 99), "T4_FLAG_COUNT_MISMATCH"),
        ("t4_a7_false_flag", mut_cert(["theorem4", "checks", 6, "discrepancy_flagged"], True), "T4_FLAG_MISMATCH_A7"),
        ("t4_a8_false_flag", mut_cert(["theorem4", "checks", 7, "discrepancy_flagged"], True), "T4_FLAG_MISMATCH_A8"),
        ("t4_a9_false_flag", mut_cert(["theorem4", "checks", 8, "discrepancy_flagged"], True), "T4_FLAG_MISMATCH_A9"),
        ("t4_a9_stale_note", mut_cert(["theorem4", "checks", 8, "note"], "stale weight 0.503 predicts +10.0%"), "T4_A9_NOTE_STALE"),
        ("t4_a11_false_flag", mut_cert(["theorem4", "checks", 10, "discrepancy_flagged"], True), "T4_FLAG_MISMATCH_A11"),
        ("t4_a14_unflagged", mut_cert(["theorem4", "checks", 13, "discrepancy_flagged"], False), "T4_FLAG_MISMATCH_A14"),
        ("t4_a15_unflagged", mut_cert(["theorem4", "checks", 14, "discrepancy_flagged"], False), "T4_FLAG_MISMATCH_A15"),
        ("t4_a1_mu_tamper", mut_cert(["theorem4", "checks", 0, "computed", "ivw_mu"], 0.12), "T4_A1_MU"),
        ("t4_a11_rho_tamper", mut_cert(["theorem4", "checks", 10, "computed", "rho_Z_shift_pct"], 1.5), "T4_A11_RHO"),
        ("t2_sc_chi2_tamper", mut_cert(["theorem2", "profile_likelihood", "shared_coupling_global_fit", "joint_2off_corr", "general_3TeV", "chi2_min"], 50.0), "T2_SC_CHI2_MIN_j_gen"),
        ("t2_sc_b95_tamper", mut_cert(["theorem2", "profile_likelihood", "shared_coupling_global_fit", "joint_2off_corr", "general_3TeV", "bayes95"], 0.05), "T2_SC_B95_j_gen"),
        ("t2_sc_kv1_overclaim", mut_cert(["theorem2", "profile_likelihood", "gfitter_alone_summary", "kv_le_1_visible", "bayes95"], 0.09), "T2_GFA_B95_kv_le_1_visible"),
        ("t4_a19_false_flag", mut_cert(["theorem4", "checks", 18, "discrepancy_flagged"], True), "T4_FLAG_MISMATCH_A19"),
        ("nll_schema_bad", mut_nll(["schema"], "pc-fake-nll/9"), "NLL_SCHEMA_MISMATCH"),
        ("manifest_byte_flip", mut_manifest(lambda d: (d / "README.md").write_text("tampered\n", encoding="utf-8") if (d / "README.md").exists() else (d / "verify.sh").write_text("tampered\n", encoding="utf-8")), "MANIFEST_"),
        ("manifest_extra_file", mut_manifest(lambda d: (d / "rogue.txt").write_text("x", encoding="utf-8")), "MANIFEST_FILE_SET_MISMATCH"),
    ]

    for name, fn, substr in tests:
        expect_fail(name, fn, substr)
    print(f"TAMPER_TESTS_REJECTED={len(tests)}/{len(tests)}")


if __name__ == "__main__":
    main()
