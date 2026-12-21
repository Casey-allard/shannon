#!/usr/bin/env python3
"""Consolidate Round-2 outputs for qd-p3-w08."""
from __future__ import annotations
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent
OUT = HERE / 'outputs'


def load(name, default=None):
    p = OUT / name
    if not p.exists():
        return default
    return json.loads(p.read_text())


def main():
    res = {"agent": "qd-p3-w08", "round": 2, "seat": "d10",
           "baseline_unchanged": True,
           "target_threshold_d10": 135093,
           "best_verified_d10_M": 134753}

    # (a)
    cert = load('m401_certificate_verification.json', {})
    plain = load('alpha5_integer_distance_distribution_MILP.json', {})
    parity = load('alpha5_parity_MILP.json', {})
    res['a_alpha5_tightening'] = {
        "theta_C7_pow5_rigorous_float": 401.94265850107064,
        "certified_integer_bound_unchanged": 401,
        "M401_integer_even_distance_distribution_exact_checks": cert.get(
            'M401_integer_even_distance_distribution', {}),
        "interpretation": "The integer + antipodal-even + bounds + maximality-second-moment distance-distribution relaxation admits M=401 (exact Q(2cos(2pi/7)) verification of all Fourier constraints), so these combinatorial/number-theoretic constraints do NOT tighten alpha(C7^5) below 401. An integer distance distribution is not a code.",
        "plain_integer_MILP_status": {k: {kk: v[kk] for kk in ('status','feasible','message') if kk in v} for k, v in (plain.get('tested_M') or {}).items()},
        "parity_MILP_status": {k: {kk: v[kk] for kk in ('status','feasible','seconds','min_fourier','all_even_nonzero') if kk in v} for k, v in parity.items() if isinstance(v, dict) and 'status' in v},
    }

    # (b)
    pb = load('private_pair_bound.json', {})
    db = load('direction_theta_bound.json', {})
    res['b_private_pair_bounds'] = {
        "second_moment_method": {
            "M367": {k: pb.get('367', {}).get(k) for k in (
                'M', 'N_outside', 'S1', 'U_max_overlap_sum_LP', 'S2_upper',
                'mean_c_outside', 'P_upper_cmax32', 'P_upper_cmax32_rounded_floor')},
            "M401": {k: pb.get('401', {}).get(k) for k in (
                'M', 'N_outside', 'S1', 'U_max_overlap_sum_LP', 'S2_upper',
                'mean_c_outside', 'P_upper_cmax32', 'P_upper_cmax32_rounded_floor')},
            "alpha_box_B0": pb.get('alpha_box_B0'),
            "rigour": "moment identities exact; U_max and the histogram LP solved numerically (HiGHS float64). Thus P<=8574 for M=367 is a numerical-interval/LP bound pending rational dual certification.",
            "meaning": "P = number of outside private neighbours of a maximal code I; a maximal code exists with M=367 under the state assumption no d5 beat; t (selected Gao pairs) <= number of centres with private neighbours <= P.",
        },
        "per_direction_theta_method_numerical": {
            "theta_bounds_by_direction_support_k": {k: v.get('theta_bound') for k, v in (db.get('direction_type_theta_bounds') or {}).items()},
            "P_upper": db.get('P_upper_int'),
            "weaker_than_second_moment": True,
        },
        "needed_for_gao": {
            "condition": "a1=s1=367, a2=s2=367 and t1*t2 >= 404; symmetric t<=20 suffices to exclude (M<=135089<135093)",
            "best_rigorous_numerical_P_bound_M367": 8574,
            "gap": "no bound anywhere near 20; a rigorous t<=20 or t1*t2<=403 remains OPEN",
        },
    }

    # (c),(d)
    tl = load('two_layer_ceilings.json', {})
    res['c_d_two_layer_ceilings'] = tl
    (OUT / 'bounds_summary_r2.json').write_text(json.dumps(res, indent=1))
    print(json.dumps({
        "a_M401_relaxation_feasible": cert.get('M401_integer_even_distance_distribution', {}).get('checks', {}).get('all_fourier_nonnegative_exact'),
        "b_P_upper_M367": pb.get('367', {}).get('P_upper_cmax32_rounded_floor'),
        "b_direction_theta_total": db.get('P_upper_int'),
        "c_fibre_ceilings": {k: v.get('ceiling_with_ambient_cap') for k, v in (tl.get('models', {}).get('F_general_nonuniform_fibres', {}) or {}).items()},
        "d_verdict": tl.get('verdict', {}).get('conclusion'),
    }, indent=1))


if __name__ == '__main__':
    main()
