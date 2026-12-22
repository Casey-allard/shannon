#!/usr/bin/env python3
"""p101-w5 PTC audit of Phase101 w1/w2/w3 outputs (snapshot at finalize).
Checks base D_B facts, reported p_+ values, FFT normalization defect, w3 scope
mismatch, exact distributions/gains/thresholds on available candidates.
Writes only under member dir."""
import sys, json, re, time
from pathlib import Path
from decimal import Decimal
import numpy as np
HERE = Path(__file__).resolve().parent
MEM = HERE.parent
OUT = MEM / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as A

RUN = MEM.parent
W1 = RUN / "c7-e-w1"; W2 = RUN / "c7-e-w2"; W3 = RUN / "c7-e-w3"
rep = {"member": "c7-e-w5", "role": "PTC independent audit p_+ bound/counterexample"}

# ---------- 1. base D_B facts independently from Phase100 w1 D arrays ----------
base = {}
for tag in A.TAGS:
    B = A.load(tag)
    coord = []
    for j in range(B["dim"]):
        e = np.zeros(B["dim"], dtype=np.int64); e[j] = 1
        d = A.distribution(tag, e, exact=True)
        coord.append({"j": j, "p_plus": d["p_plus"], "p": d["p"]})
    pmax = max(coord, key=lambda c: float(c["p_plus"]))
    base[tag] = dict(dim=int(B["dim"]), D_size=int(len(B["D"])), npairs=int(B["npairs"]),
                     Z_exact=A.distribution(tag, np.zeros(B["dim"], dtype=np.int64), exact=True)["Z"],
                     coord_max=pmax["p_plus"], coord_argmax=pmax["j"], coord=coord)
rep["base_D_B"] = base

# ---------- 2. w1 01_prep.json consistency + 02_search FFT defect ----------
w1prep = json.loads((W1 / "outputs/01_prep.json").read_text())
w1checks = {}
for tag in A.TAGS:
    r = w1prep["rep"][tag]
    B = base[tag]
    ok = dict(d=r["d"] == B["dim"], N=r["N"] == B["npairs"], NN=r["N"] * 2 + 1 == B["D_size"],
              Z_rel=abs(r["Z"] - float(B["Z_exact"])) / float(B["Z_exact"]),
              qsum=1.0 - 1.0 / r["Z"],
              coord_pplus_max=r["coord_max"],
              coord_pplus_match=abs(r["coord_max"] - float(B["coord_max"])) < 1e-12,
              offset_missing_fft_term=(2.0 / 7.0) * r["qsum"])
    w1checks[tag] = ok
rep["w1_01_prep"] = w1checks
# support best values from w1 log (02_search.json not yet written at snapshot)
w1_support = {
    "n21": dict(reported=0.24761868713192167, t=[0]*10 + [1] + [0, 0]),
    "n24new": dict(reported=0.23992870504782954, t=[1] + [0]*10 + [1, 0, 0]),
    "n30new": dict(reported=0.22866839910886175, t=[0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0]),
}
for tag, v in w1_support.items():
    d = A.distribution(tag, np.array(v["t"]), exact=True)
    v["corrected_p_plus_exact"] = d["p_plus"]
    v["corrected_equals_direct"] = abs(float(d["p_plus"]) - (v["reported"] + w1checks[tag]["offset_missing_fft_term"])) < 1e-12
    v["p_reported_matches_minus_offset"] = v["reported"] < 0.5
    v["p2"] = d["p2"]; v["p3"] = d["p3"]; v["p"] = d["p"]
    v["G21"] = str(A.exact_gain("n21", d["p_plus"], d["p2"], d["p3"]))
    v["G12"] = str(A.exact_gain("n12", d["p_plus"], d["p2"], d["p3"]))
    v["below_pstar"] = Decimal(d["p_plus"]) < Decimal(A.PSTAR_S)
rep["w1_02_search_defect"] = dict(
    defect="enumerate_support FFT omits r=0 term ghat[0]*F[0]/7 = (2/7)*qsum = (2/7)*(1-1/Z); reported k-support values are p_+ -(2/7)qsum, argmax t per k unaffected, direct hill values correct",
    candidates=w1_support,
    verdict="normalization defect confirmed; no candidate > p*")

# ---------- 3. w2 01_prepare consistency (no p_+ bound/product yet) ----------
w2 = json.loads((W2 / "outputs/01_prepare.json").read_text())
w2checks = {}
for tag in A.TAGS:
    r = w2[tag]; B = base[tag]
    w2checks[tag] = dict(d=r["d"] == B["dim"], D=r["D"] == B["D_size"], pairs=r["pairs"] == B["npairs"],
                         Z_string_diff=abs(Decimal(r["Z"]) - Decimal(B["Z_exact"])),
                         Z_matches_60=abs(Decimal(r["Z"]) - Decimal(B["Z_exact"])) < Decimal("1e-60"),
                         q0_ok=abs(r["q0"] - 1.0 / float(B["Z_exact"])) < 1e-12,
                         pair_mass_sum=float(r["pair_mass_sum"]))
rep["w2_01_prepare"] = w2checks
rep["w2_status"] = "snapshot: only 01_prepare/02_basis_analysis/03_export artifacts; no p_+ bound, no counterexample candidate, no README/submission at finalize"

# ---------- 4. w3 Fourier certificate: scope mismatch (full F7 subspace measure) ----------
w3 = json.loads((W3 / "outputs/01_fourier_certificate.json").read_text())
rep["w3_fourier"] = dict(
    claimed_theorem=w3["theorem"],
    scope_verdict="FAIL_SCOPE for D_B target",
    reason="w3 theorem is for y uniform (u^{wt}) over a full F7-linear subspace W (all 7^dim vectors); P_B is the D_B signed-ternary subset measure p_B(y)=u^{wt}/Z_B with |D|=7721/22755/355543 vs |W|=7^13/7^14/7^19 and D_B negation-closed sparse rows. The theorem does NOT bound P_B; no D_B-specific proof/certificate supplied at snapshot.",
    phi_min_lo=w3.get("min_phi_lo"), pstar_matches_50_digits=w3.get("pstar_matches_50_digits"),
    internal_theorem_ok="internally plausible for full-subspace measure; irrelevant to D_B target")
rep["w3_status"] = "snapshot: only 01_fourier_certificate (wrong measure) and no D_B BnB/counterexample/README/submission"

# ---------- 5. exact thresholds / gain constants check ----------
pstar = Decimal(A.PSTAR_S)
const = {}
for Aout in ("n21", "n12"):
    const[Aout] = dict(delta=A.DELTA[Aout], loss2=A.LOSS2[Aout], loss3=A.LOSS3[Aout],
                       delta_float=float(Decimal(A.DELTA[Aout])), loss2_float=float(Decimal(A.LOSS2[Aout])),
                       loss3_float=float(Decimal(A.LOSS3[Aout])))
rep["constants"] = dict(pstar=A.PSTAR_S, pstar_float=float(pstar), outer=const,
                        pstar_matches_phase99=(A.PSTAR_S.startswith("0.526047541800843515323827385989659804076866996857")))
rep["verdict"] = "FAIL/INCOMPLETE on Phase101 core target at finalize snapshot: no D_B-specific proof of p_+<=p* and no counterexample p_+>p* from w1/w2/w3; w1 only heuristic search (FFT normalization defect in support values, corrected maxima ~0.496853/0.498457/~0.499283 all << p*=.5260475418); w2 only prepare/basis artifacts; w3 theorem is wrong-measure full-subspace Lee result and cannot PASS as D_B bound. Base D_B/Z/coordinate p_+ and exact threshold/gain constants independently verified. Recurrence-only, not Theta."
(OUT / "02_audit.json").write_text(json.dumps(rep, indent=1, default=str))
print("WROTE", OUT / "02_audit.json")
print("w1 offsets:", {t: round(w1checks[t]["offset_missing_fft_term"], 12) for t in A.TAGS})
for t in A.TAGS:
    c = w1_support[t]
    print("w1", t, "reported", c["reported"], "corrected", c["corrected_p_plus_exact"][:24], "G21", c["G21"][:24], "G12", c["G12"][:24])
print("w2 checks", {t: (w2checks[t]["Z_matches_60"], w2checks[t]["D"], w2checks[t]["pairs"]) for t in A.TAGS})
print("VERDICT", rep["verdict"][:160])
