#!/usr/bin/env python3
"""Extract read-only prior reference numbers (Stage 32 / Stage 41) and compute comparison ratios."""
import hashlib, json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = HERE
while not os.path.isdir(os.path.join(ROOT, "research", "05_exact_theta_stages")):
    ROOT = os.path.dirname(ROOT)
S41 = os.path.join(ROOT, "research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m1_wp1_1_c7_results.json")
S32 = os.path.join(ROOT, "research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/s32_3_receipts.json")

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def main():
    th = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    out = {"theta_C7": th, "theta_C7_sq": th ** 2, "theta_C7_cube": th ** 3, "alpha_C7_cube": 33}
    prior = json.load(open(S41))
    ref = {}
    for nname in ("C7_pow2", "C7_pow3"):
        p = prior[nname]
        for mode in ("C7_2_pos", "C7_3_pos"):
            if mode in p:
                v = p[mode]
                ref[nname + "_" + mode] = {
                    "LB_strict": v["primal_cert"]["lb_strict_pd_cert"],
                    "UB_trace": v["dual_affine_trace"]["ub_affine_trace_cert"],
                    "UB_l1": v["dual_psd_l1"]["ub_psd_l1_cert"],
                    "raw_P": v["p_obj_raw"], "raw_D": v["d_obj_raw"],
                    "min_eig_lb": v["primal_cert"]["strict_certified_min_eig_lb"],
                }
    out["prior_stage41_C7_Las2_pos"] = ref
    out["prior_stage41_source"] = os.path.relpath(S41, ROOT)
    out["prior_stage41_sha256"] = sha(S41)
    receipts = json.load(open(S32))
    # locate 3pt numbers by recursive scan
    found = []
    def walk(o, path=""):
        if isinstance(o, dict):
            for k, v in o.items():
                if isinstance(v, (int, float)) and (("35.127" in str(v)) or ("35.243" in str(v)) or ("10.259" in str(v)) or ("10.260" in str(v))):
                    found.append([path + "/" + k, v])
                elif isinstance(v, (dict, list)):
                    walk(v, path + "/" + k)
        elif isinstance(o, list):
            for i, v in enumerate(o):
                if isinstance(v, (dict, list)):
                    walk(v, path + "/" + str(i))
                elif isinstance(v, (int, float)) and any(t in str(v) for t in ("35.127", "35.243", "10.259", "10.260")):
                    found.append([path + "/" + str(i), v])
    walk(receipts)
    out["prior_stage32_3pt_numbers_found"] = found
    out["prior_stage32_source"] = os.path.relpath(S32, ROOT)
    out["prior_stage32_sha256"] = sha(S32)
    # comparisons using Stage-41 prior certified values (our own n=3 run did not converge)
    las2_n3 = ref["C7_pow3_C7_3_pos"]["UB_trace"]
    las2_n3_lb = ref["C7_pow3_C7_3_pos"]["LB_strict"]
    las2_n2 = ref["C7_pow2_C7_2_pos"]["UB_trace"]
    pt3 = 35.12730932  # Stage-32 receipt full S3-3pt with nonnegativity + BF
    pt3_bucket = 35.127881
    out["ratios"] = {
        "theta3pt_s32_over_theta_cube": pt3 / th ** 3,
        "theta3pt_bucket27_over_theta_cube": pt3_bucket / th ** 3,
        "las2_n3_UB_over_theta_cube": las2_n3 / th ** 3,
        "las2_n3_LB_over_theta_cube": las2_n3_lb / th ** 3,
        "las2_n3_UB_root": las2_n3 ** (1 / 3),
        "las2_n3_LB_root": las2_n3_lb ** (1 / 3),
        "theta3pt_root": pt3 ** (1 / 3),
        "las2_n2_UB_over_theta_sq": las2_n2 / th ** 2,
        "las2_n2_UB_root": las2_n2 ** 0.5,
    }
    out["gaps"] = {
        "theta_cube_minus_level1": th ** 3 - th ** 3,
        "level1_minus_bucket27_theta3": th ** 3 - pt3_bucket,
        "level1_minus_s32_theta3pt": th ** 3 - pt3,
        "s32_theta3pt_minus_las2_n3_UB": pt3 - las2_n3,
        "bucket27_theta3_minus_las2_n3_UB": pt3_bucket - las2_n3,
        "las2_n3_UB_minus_alpha33": las2_n3 - 33.0,
        "las2_n3_LB_minus_alpha33": las2_n3_lb - 33.0,
        "submultiplicativity_product_las2n2UB_times_theta": las2_n2 * th,
        "las2_n3_UB_minus_las2n2UB_times_theta": las2_n3 - las2_n2 * th,
        "las2_n3_UB_over_las2n2UB_step": las2_n3 / las2_n2,
        "theta_cube_times_theta_inverse": th ** 3 / th,
    }
    out["theta_cube_brief_typo_check"] = {
        "brief_quoted_36.517666_minus_exact": 36.517666 - th ** 3,
        "exact_cube": th ** 3,
    }
    with open(os.path.join(HERE, "out", "comparison.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
