#!/usr/bin/env python3
"""Track M — collect every recorded number into RESULTS.json (reads the json/log outputs of all Track-M scripts)."""
import glob
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))


def jl(p):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return None


def last_jsons(p):
    out = []
    if not os.path.exists(p):
        return out
    with open(p) as f:
        for line in f:
            line = line.strip()
            if line.startswith("{"):
                try:
                    out.append(json.loads(line))
                except Exception:
                    pass
    return out


def readlines(p):
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return [line.strip() for line in f]


def ils(p):
    if not os.path.exists(p):
        return None
    with open(p) as f:
        txt = f.read()
    seed = re.search(r"seed=(\d+)", txt)
    best = re.findall(r"best=(\d+)", txt)
    t = re.findall(r"t=(\d+) cur", txt)
    return {"log": os.path.relpath(p, HERE), "seed": int(seed.group(1)) if seed else None,
            "best": int(best[-1]) if best else None, "elapsed_s": int(t[-1]) if t else 0,
            "done": "DONE" in txt}


R = {"track": "M", "conventions": "C_7^5 rows in Z_7^5; u~v iff all coordinate cyclic distances <= 1, u != v",
     "thresholds": {"per5": 367.5485, "square": 135093, "cube": 49652700}}

R["frame_structure"] = {
    "X_is_Aut_image_of_I": False, "Stab_Aut_I": 1, "Stab_Aut_X": 5,
    "X_is_AGL5F7_image_of_I": False, "fourier_spectrum_max_diff": 880.255,
    "dual_bohr_phi_of_I_internal_edges": 347, "dual_bohr_phi_of_I_overlap_X": 147,
    "source": "m0_explore.py, m0b_affine_check.py",
    "frame_flip_closure": jl(os.path.join(HERE, "frames/closure_meta.json")),
}
R["M1"] = {"part3_unions": jl(os.path.join(HERE, "m1/part3_meta.json")), "alpha": {}, "theta_admm": {},
           "theta_scs_dual_crosscheck": jl(os.path.join(HERE, "m1/scs_dual.json")),
           "theta_scs_dual_crosscheck_b": jl(os.path.join(HERE, "m1/scs_dual_b.json")),
           "scs_primal_attempt_inaccurate": jl(os.path.join(HERE, "logs/partial/scs_primal_g710_inaccurate.json")),
           "cert_check": {}, "mis_verify": last_jsons(os.path.join(HERE, "logs/verify_mis.log")),
           "monotonicity_note": "theta is monotone under induced subgraphs: G_710 is contained in g3frame and in all four part3 unions; G_712 in gbridge900; so their LBs can be raised to theta_LB(G_710)=368.510470 resp. theta_LB(G_712)=368.889936",
           "step18_comparison": {"G710_step18_primal_scs": 368.5398, "G710_step18_cert_ub": 368.6363,
                                 "Gbridge900_step18_primal_scs": 368.9432, "Gbridge900_step18_cert_ub": 368.9529,
                                 "note": "Step-18 'primal' values exceed the certified UBs found here (368.5110 / 368.9107): they were SCS overshoots, not lower bounds"}}
for p in sorted(glob.glob(os.path.join(HERE, "m1/alpha_*.json"))):
    R["M1"]["alpha"][os.path.basename(p)] = jl(p)
for p in sorted(glob.glob(os.path.join(HERE, "theta/*_theta.json"))):
    R["M1"]["theta_admm"][os.path.basename(p)] = jl(p)
for d in last_jsons(os.path.join(HERE, "logs/cert_check.log")):
    R["M1"]["cert_check"][os.path.basename(d["cert"])] = d
R["M2"] = {"frames_meta": jl(os.path.join(HERE, "frames/frames_meta.json")), "alpha": {}, "theta": {},
           "tbox": jl(os.path.join(HERE, "frames/tbox.json")), "tbox_log": readlines(os.path.join(HERE, "logs/m2_tbox.log")),
           "T_order_mod7": 42,
           "ports_in_frames": jl(os.path.join(HERE, "frames/ports_in_frames.json")),
           "ovl_K3_solver_log_bracket": {"theta_lb": 367.37269381, "theta_ub": 367.37685773, "note": "solver-certified at last check (log theta_m2/U_ovl_K3_admm.log), run stopped for thread budget; not independently re-checked"},
           "theta_C7_pow5": 401.9426585010709}
for p in sorted(glob.glob(os.path.join(HERE, "m2/alpha_*.json"))):
    R["M2"]["alpha"][os.path.basename(p)] = jl(p)
for p in sorted(glob.glob(os.path.join(HERE, "theta_m2/*_theta.json"))):
    R["M2"]["theta"][os.path.basename(p)] = jl(p)
R["M3"] = {"twins": jl(os.path.join(HERE, "logs/m3_twins.json")),
           "chi_f_bar": {os.path.basename(p): jl(p) for p in sorted(glob.glob(os.path.join(HERE, "m3/*_chi_f.json")))},
           "block_seeds": jl(os.path.join(HERE, "m3/block_seeds.json")),
           "atom_quotient": {}, "ils": {}, "verify": last_jsons(os.path.join(HERE, "logs/verify_power.log"))}
for p in sorted(glob.glob(os.path.join(HERE, "m3/atomq_*.json"))):
    d = jl(p)
    if d:
        R["M3"]["atom_quotient"][os.path.basename(p)] = {k: v for k, v in d.items() if k not in ("atoms", "chosen_tuples")}
for p in sorted(glob.glob(os.path.join(HERE, "m3/ils_*.log"))):
    R["M3"]["ils"][os.path.basename(p)] = ils(p)
extra = jl(os.path.join(HERE, "m3/upper_bounds.json"))
if extra:
    R["M3"]["upper_bounds"] = extra
with open(os.path.join(HERE, "RESULTS.json"), "w") as f:
    json.dump(R, f, indent=1)
print("wrote RESULTS.json")
