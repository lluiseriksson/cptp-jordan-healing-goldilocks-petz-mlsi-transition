import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verify"))
import verify_zero_float as vzf


def test_suite1_cptp_jordan_healing():
    r = vzf.suite1_cptp_jordan_healing_and_obstruction()
    assert len(r["dimensions"]) == 3
    assert all(d["all_4_thermal_regimes_isotropic"] for d in r["dimensions"])


def test_suite2_n3_affine_petz_and_goldilocks():
    r = vzf.suite2_n3_affine_petz_and_goldilocks()
    assert r["Goldilocks_f2_exact"] == "-23/66"
    assert r["Goldilocks_kappa_exact"] == "12/11"
    assert r["complete_five_metric_reversal_certified"] is True


def test_suite3_sign_separation_and_n4():
    r = vzf.suite3_n3_sign_separation_and_n4_inversion()
    assert r["N3_H0110_SLD_lt_minus_17_100"] is True
    assert r["N3_H0110_BKM_gt_17_100"] is True
    assert r["N4_full_inversion_HARM_lt_SLD_lt_WY_lt_BKM_lt_KMS_lt_Gold"] is True


def test_suite4_global_mlsi_eta_1_9():
    r = vzf.suite4_n3_global_mlsi_critical_eta_1_9()
    assert r["D_u_certified_positive_540_graded_boxes_on_010_080"] is True
    assert r["D_u_tail_certified_gt_250_on_080_umax"] is True
    assert r["N3_sublocal_witness_at_eta_1_10_certified"] is True


def test_suite5_finite_omega_healing():
    r = vzf.suite5_finite_omega_healing_and_detuning()
    assert r["healed_kappa_SLD_in_79_80_over_100"] is True
    assert r["cone_obstructed_kappa_SLD_lt_minus_38"] is True
    assert r["detuned_wp_51_100_kappa_SLD_lt_70_100"] is True


def test_suite6_ast_audit():
    r = vzf.suite6_ast_audit()
    assert r["status"] == "ZERO_FLOAT_AST_CLEAN"
    assert r["float_consts"] == 0
