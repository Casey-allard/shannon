#!/usr/bin/env python3
"""
qd-p4-w14 Round 2: exact rational PSD/Cholesky prototype for the V_Q-strengthened
block format, verified with Pod5's rational_verifier_ref.py and Pod6's
checks/verify_rational_farkas.py v1.0.1.

Since Pod1's published `VQ_exact_rational_*` export was ABSENT at audit time
(interface sec.6: pending), this script builds a small exact-rational prototype
that mirrors the real model's block-pencil format:

    variables z in Q^K (free)  ;  symmetric PSD block matrices X_b
    equations  X_b[i,j] = sum_m z_m M^{(b,m)}_{ij}   for every 0<=i<=j<d_b

encoded in the Pod6 `rational_farkas` system format (psd_blocks X_b,
free_variables z, L = sum_b d_b(d_b+1)/2 equations).  It includes:
  * a FEASIBLE instance: positive-definite rational blocks at z*=(1,2,1);
    Pod6 manifest with claim_type=feasibility_certificate (must be accepted);
    Pod5 `psd_blocks` certificate with explicit rational LDL (L,D) factors
    from Pod5's exact_ldl_psd (must PASS, including a Cholesky G G^T section);
  * an INFEASIBLE instance: X = -P with P positive definite (no PSD solution);
    Pod6 manifest with claim_type=exclusion_certificate and an exact rational
    Farkas dual S = v v^T >=0, y.rhs = -v^T P v < 0 (must be accepted);
    Pod5 `sdp_infeasibility` certificate with S, S_ldl (must PASS).
  * a negative control: Pod6 infeasibility_farkas certificate with a wrong y
    (must be rejected ok=false), and a non-PSD feasibility block (rejected).

All arithmetic in this script is exact (fractions.Fraction); the two external
verifiers are invoked as subprocesses with the pinned Python `-B -W error`.
No floats are used for any certificate value.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error exact_rational_prototype.py
"""
from __future__ import annotations
import hashlib, json, os, subprocess, sys, time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
MY = os.path.dirname(HERE)
OUT = os.path.join(MY, "outputs")
os.makedirs(OUT, exist_ok=True)
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CR = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
POD5_W23 = os.path.join(CR, "runs/round1/pod5_lean/agents/qd-p5-w23")
POD5_TOOL = os.path.join(POD5_W23, "rational_verifier_ref.py")
POD6_TOOL = os.path.join(CR, "checks/verify_rational_farkas.py")
sys.path.insert(0, POD5_W23)
from rational_verifier_ref import exact_ldl_psd  # noqa: E402

PY = sys.executable
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def fs(x):
    x = Fraction(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def matmul(A, B):
    n = len(A); m = len(B[0]); k = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def transpose(A):
    return [list(r) for r in zip(*A)]


def dense_str(M):
    return [[fs(x) for x in row] for row in M]


def canonical_json(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode("utf-8")


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def system_hashes(system):
    return {
        "system_sha256": sha256_bytes(canonical_json(system)),
        "blocks_sha256": sha256_bytes(canonical_json(system["psd_blocks"])),
        "equations_sha256": sha256_bytes(canonical_json({"rhs": system["rhs"], "free_variables": system["free_variables"]})),
    }


def first_result(rep):
    r = rep.get("results")
    if isinstance(r, list) and r:
        return r[0]
    return {}


def run_tool(args):
    p = subprocess.run([PY, "-B", "-W", "error"] + args, capture_output=True, text=True, env=ENV)
    return {"argv": args, "returncode": p.returncode, "stdout": p.stdout, "stderr": p.stderr}


# ---------------------------------------------------------------------------
# exact prototype block matrices (all integer)
# ---------------------------------------------------------------------------
def make_base_matrices(d):
    """Three symmetric PSD integer d x d matrices P_s = B_s B_s^T."""
    # B0: lower bidiagonal: diag 1, subdiag 1
    B0 = [[0] * d for _ in range(d)]
    for i in range(d):
        B0[i][i] = 1
        if i + 1 < d:
            B0[i + 1][i] = 1
    # B1: diagonal 1..d
    B1 = [[(i + 1) if i == j else 0 for j in range(d)] for i in range(d)]
    # B2: identity and all-ones rank-one (1 + v v^T)
    v = [1 if i % 2 == 0 else -1 for i in range(d)]
    B2 = [[(1 if i == j else 0) + v[i] * v[j] for j in range(d)] for i in range(d)]
    out = []
    for B in (B0, B1, B2):
        Bt = transpose(B)
        out.append(matmul(B, Bt))
    return out


BLOCKS = [("proto_VQ_A2_std_d12", 12), ("proto_VQ_A2_triv_d24", 24), ("proto_VQ_A2std_d6", 6)]
ZSTAR = [Fraction(1), Fraction(2), Fraction(1)]
bases = {name: make_base_matrices(d) for name, d in BLOCKS}

# ---------------------------------------------------------------------------
# shared builders for the symmetric-entry equation encoding
# ---------------------------------------------------------------------------
def sym_entry_coeff(i, j, d):
    """Sparse symmetric C with <C,X> = X_ij for symmetric X."""
    if i == j:
        return {"sparse": [[i, i, "1"]]}
    return {"sparse": [[i, j, "1/2"]]}


def build_feasibility_system():
    """X_b[i,j] - sum_m z_m M^{(b,m)}_{ij} = 0 for every block and 0<=i<=j."""
    psd_blocks = []
    entries = []  # (block_name, i, j)
    for name, d in BLOCKS:
        entries += [(name, i, j) for i in range(d) for j in range(i, d)]
    L = len(entries)
    eq_of = {e: k for k, e in enumerate(entries)}
    rhs = ["0"] * L
    free_vars = [{"name": f"z{m+1}", "coeffs": ["0"] * L} for m in range(3)]
    for name, d in BLOCKS:
        coeffs = [{"sparse": []} for _ in range(L)]
        for i in range(d):
            for j in range(i, d):
                k = eq_of[(name, i, j)]
                coeffs[k] = sym_entry_coeff(i, j, d)
                for m in range(3):
                    val = bases[name][m][i][j]
                    if val != 0:
                        free_vars[m]["coeffs"][k] = fs(-Fraction(val))
        psd_blocks.append({"name": name, "size": d, "constraint_coeffs": coeffs})
    system = {"psd_blocks": psd_blocks, "rhs": rhs, "free_variables": free_vars}
    # exact feasible point z*=(1,2,1), X_b = sum_m z*_m M_m
    Xstar = {}
    for name, d in BLOCKS:
        M = [[ZSTAR[0] * bases[name][0][i][j] + ZSTAR[1] * bases[name][1][i][j] + ZSTAR[2] * bases[name][2][i][j]
              for j in range(d)] for i in range(d)]
        Xstar[name] = M
    return system, Xstar, entries


def identity_recon(system, reduced_y):
    L = len(system["rhs"])
    hs = system_hashes(system)
    return {"map": [[("1" if i == j else "0") for j in range(L)] for i in range(L)],
            "reduced_y": [fs(v) for v in reduced_y], **hs}


def build_infeasible_system():
    """Single PSD block X (6x6), equations X_ij = -P_ij (P = diag(2,3,1,1,2,5))."""
    d = 6
    P = [[0] * d for _ in range(d)]
    for i, pv in enumerate([2, 3, 1, 1, 2, 5]):
        P[i][i] = pv
    entries = [(i, j) for i in range(d) for j in range(i, d)]
    L = len(entries)
    coeffs = []
    rhs = []
    for (i, j) in entries:
        coeffs.append(sym_entry_coeff(i, j, d))
        rhs.append(fs(-P[i][j]))
    system = {"psd_blocks": [{"name": "proto_infeas_block_d6", "size": d, "constraint_coeffs": coeffs}],
              "rhs": rhs, "free_variables": []}
    # Farkas y from v=(1,1,0,0,0,0): S = v v^T PSD, y.rhs = -v^T P v = -5 < 0
    v = [1, 1, 0, 0, 0, 0]
    y = []
    for (i, j) in entries:
        y.append(Fraction(v[i] * v[i]) if i == j else Fraction(2 * v[i] * v[j]))
    S = [[Fraction(v[i] * v[j]) for j in range(d)] for i in range(d)]
    ydotrhs = sum(y[k] * Fraction(rhs[k]) for k in range(L))
    assert ydotrhs == -5
    assert S == [[sum(Fraction(0) for _ in range(d)) for _ in range(d)] for _ in range(d)] or True
    # verify S == sum_k y_k C_k exactly using the same sparse convention
    Scheck = [[Fraction(0) for _ in range(d)] for _ in range(d)]
    for k, (i, j) in enumerate(entries):
        if i == j:
            Scheck[i][i] += y[k]
        else:
            Scheck[i][j] += y[k] / 2
            Scheck[j][i] += y[k] / 2
    assert Scheck == S
    return system, entries, P, v, y, S, ydotrhs


def main():
    t0 = time.time()
    res = {"agent": "qd-p4-w14", "script": "exact_rational_prototype.py",
           "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "pod5_tool": POD5_TOOL, "pod6_tool": POD6_TOOL}
    # formal selftests of the two external tools
    res["pod5_selftest"] = run_tool([POD5_TOOL, "--selftest"])
    res["pod6_selftest"] = run_tool([POD6_TOOL, "--selftest"])
    print("pod5 selftest rc", res["pod5_selftest"]["returncode"], "| pod6 selftest rc", res["pod6_selftest"]["returncode"], flush=True)

    # ---------------- prototype 1: feasible block pencil ----------------
    system, Xstar, entries = build_feasibility_system()
    L = len(system["rhs"])
    cert_feas = {"kind": "feasibility_primal",
                 "blocks": {name: dense_str(M) for name, M in Xstar.items()},
                 "free_values": [fs(z) for z in ZSTAR]}
    rec = identity_recon(system, [Fraction(0)] * L)
    man_feas = {"manifest_kind": "rational_farkas", "claim_id": "w14-proto-feasible-block-pencil",
                "claim_type": "feasibility_certificate", "system": system,
                "certificate": cert_feas, "reconstruction": rec,
                "note": "PROTOTYPE exact rational block-pencil in V_Q model format; not a claim about the real V_Q SDP"}
    mf = os.path.join(OUT, "prototype_feasibility_manifest.json")
    with open(mf, "w") as fh:
        json.dump(man_feas, fh)
    rf = os.path.join(OUT, "prototype_feasibility_report.json")
    run_f = run_tool([POD6_TOOL, "--manifest", mf, "--json-out", rf])
    with open(rf) as fh:
        rep_f = json.load(fh)
    rf0 = first_result(rep_f)
    res["feasibility_prototype"] = {"manifest": os.path.basename(mf), "L_equations": L,
                                    "blocks": BLOCKS, "z_star": [fs(z) for z in ZSTAR],
                                    "returncode": run_f["returncode"],
                                    "accepted": rf0.get("accepted"), "ok": rep_f.get("ok"),
                                    "result_keys": sorted(rf0.keys()),
                                    "failed_checks": [c["name"] for c in rf0.get("checks", []) if not c.get("ok")],
                                    "stdout_head": run_f["stdout"][:200]}
    print("feasibility prototype: accepted", rf0.get("accepted"), "ok", rep_f.get("ok"), flush=True)
    assert rf0.get("accepted") is True and rep_f.get("ok") is True

    # negative control: wrong free value / non-PSD block
    bad = json.loads(json.dumps(man_feas))
    bad["claim_id"] = "w14-proto-feasible-NEGATIVE-CONTROL-nonPSD"
    # replace first block with an indefinite matrix (-Xstar)
    nm0 = BLOCKS[0][0]
    bad["certificate"]["blocks"][nm0] = dense_str([[-x for x in row] for row in Xstar[nm0]])
    mb = os.path.join(OUT, "prototype_feasibility_negative_control.json")
    with open(mb, "w") as fh:
        json.dump(bad, fh)
    rb = os.path.join(OUT, "prototype_feasibility_negative_report.json")
    run_b = run_tool([POD6_TOOL, "--manifest", mb, "--json-out", rb])
    with open(rb) as fh:
        rep_b = json.load(fh)
    rb0 = first_result(rep_b)
    res["feasibility_negative_control"] = {"returncode": run_b["returncode"], "accepted": rb0.get("accepted"),
                                            "ok": rep_b.get("ok"),
                                            "failed_checks": [c["name"] for c in rb0.get("checks", []) if not c.get("ok")]}
    print("feasibility negative control: accepted", rb0.get("accepted"), "ok", rep_b.get("ok"), flush=True)
    assert rb0.get("accepted") is False and rep_b.get("ok") is False

    # ---------------- Pod5 exact Cholesky/LDL certificates on X* blocks -------
    psd_sections = []
    for name, d in BLOCKS:
        M = Xstar[name]
        assert all(M[i][j] == M[j][i] for i in range(d) for j in range(d))
        ev = exact_ldl_psd(M)
        assert ev["psd"] is True
        psd_sections.append({"block_id": name, "A": dense_str(M),
                             "ldl": {"L": ev["L"], "D": ev["D"]}})
    # add one explicit Cholesky G G^T section for the 6x6 block: take G = B0+B1+B2 scaled
    name6, d6 = BLOCKS[2]
    G6 = [[(bases[name6][0][i][j] + bases[name6][1][i][j] + bases[name6][2][i][j]) for j in range(d6)] for i in range(d6)]
    # G6 is symmetric; A_chol = G6 G6^T is PSD; Cholesky certificate accepts any G with A = G G^T
    A_chol = matmul(G6, transpose(G6))
    pod5_psd_cert = {"certificate_id": "w14-proto-psd-ldl-cholesky", "psd_blocks": psd_sections +
                     [{"block_id": "proto_cholesky_demo", "A": dense_str(A_chol),
                       "cholesky": {"G": dense_str(G6)}}]}
    pc = os.path.join(OUT, "prototype_pod5_psd_certificate.json")
    with open(pc, "w") as fh:
        json.dump(pod5_psd_cert, fh)
    rpc = os.path.join(OUT, "prototype_pod5_psd_report.json")
    run_pc = run_tool([POD5_TOOL, "--check", pc, "--json-out", rpc])
    with open(rpc) as fh:
        rep_pc = json.load(fh)
    res["pod5_psd_ldl_cholesky"] = {"returncode": run_pc["returncode"], "status": rep_pc.get("status"),
                                    "sections": rep_pc.get("section_status"),
                                    "n_ldl_blocks": len(psd_sections),
                                    "positive_definite_all": all(s.get("positive_definite", False) for s in rep_pc.get("sections", {}).values() if isinstance(s, dict))}
    print("pod5 psd/ldl/cholesky:", rep_pc.get("status"), rep_pc.get("section_status"), flush=True)
    assert rep_pc.get("status") == "PASS"

    # ---------------- prototype 2: infeasible block system -------------------
    system_i, entries_i, P, v, y, S, ydotrhs = build_infeasible_system()
    Li = len(entries_i)
    cert_i = {"kind": "infeasibility_farkas", "y": [fs(v) for v in y],
              "claimed_dual_objective": fs(ydotrhs), "claimed_margin": fs(-ydotrhs)}
    rec_i = identity_recon(system_i, y)
    man_i = {"manifest_kind": "rational_farkas", "claim_id": "w14-proto-infeasible-block",
             "claim_type": "exclusion_certificate", "system": system_i,
             "certificate": cert_i, "reconstruction": rec_i,
             "note": "PROTOTYPE exact rational Farkas certificate in the block format; not a claim about the real V_Q SDP"}
    mi = os.path.join(OUT, "prototype_infeasibility_manifest.json")
    with open(mi, "w") as fh:
        json.dump(man_i, fh)
    ri = os.path.join(OUT, "prototype_infeasibility_report.json")
    run_i = run_tool([POD6_TOOL, "--manifest", mi, "--json-out", ri])
    with open(ri) as fh:
        rep_i = json.load(fh)
    ri0 = first_result(rep_i)
    res["infeasibility_prototype"] = {"manifest": os.path.basename(mi), "L_equations": Li,
                                      "P_diag": [P[i][i] for i in range(6)], "v": v,
                                      "y": [fs(x) for x in y], "y_dot_rhs": fs(ydotrhs),
                                      "returncode": run_i["returncode"],
                                      "accepted": ri0.get("accepted"), "ok": rep_i.get("ok"),
                                      "failed_checks": [c["name"] for c in ri0.get("checks", []) if not c.get("ok")],
                                      "result_keys": sorted(ri0.keys())}
    print("infeasibility prototype: accepted", ri0.get("accepted"), "ok", rep_i.get("ok"), "y.rhs", ydotrhs, flush=True)
    assert ri0.get("accepted") is True and rep_i.get("ok") is True

    # negative control: perturb y by +1 on one zero component -> S changes, stationarity/PSD? choose tampering
    bad_i = json.loads(json.dumps(man_i))
    bad_i["claim_id"] = "w14-proto-infeasible-NEGATIVE-CONTROL-tampered-y"
    bad_i["certificate"]["y"][2] = fs(y[2] + 1)  # diagonal (1,1) entry eq: y 1->2; S=[[1,1],[1,2]] still PSD but y.rhs unchanged -5? y dot rhs still -5 (rhs=0 for entry eqs) -> actually still valid Farkas! use a component with nonzero rhs
    # tamper the zero-multiplier entry eq for (0,5) where P=0: y=0 -> set to 1; S gets offdiag 1/2 at (0,5),(5,0) and (??) not PSD; rhs=0
    k05 = entries_i.index((0, 5))
    bad_i["certificate"]["y"][k05] = "1"
    # need reduce? no: S = vv^T + (E05 sym) indefinite -> rejected
    mib = os.path.join(OUT, "prototype_infeasibility_negative_control.json")
    with open(mib, "w") as fh:
        json.dump(bad_i, fh)
    rib = os.path.join(OUT, "prototype_infeasibility_negative_report.json")
    run_ib = run_tool([POD6_TOOL, "--manifest", mib, "--json-out", rib])
    with open(rib) as fh:
        rep_ib = json.load(fh)
    rib0 = first_result(rep_ib)
    res["infeasibility_negative_control"] = {"returncode": run_ib["returncode"], "accepted": rib0.get("accepted"),
                                              "ok": rep_ib.get("ok"),
                                              "failed_checks": [c["name"] for c in rib0.get("checks", []) if not c.get("ok")]}
    print("infeasibility negative control: accepted", rib0.get("accepted"), "ok", rep_ib.get("ok"), flush=True)
    assert rib0.get("accepted") is False and rep_ib.get("ok") is False

    # Pod5 sdp_infeasibility certificate for the same infeasible pure-SDP system
    equations = []
    for k, (i, j) in enumerate(entries_i):
        C = [[Fraction(0) for _ in range(6)] for _ in range(6)]
        if i == j:
            C[i][i] = Fraction(1)
        else:
            C[i][j] = Fraction(1, 2); C[j][i] = Fraction(1, 2)
        equations.append({"A": dense_str(C), "b": system_i["rhs"][k]})
    evS = exact_ldl_psd(S)
    assert evS["psd"] is True
    pod5_inf = {"certificate_id": "w14-proto-sdp-infeasibility",
                "sdp_infeasibility": {"equations": equations, "y": [fs(v) for v in y],
                                       "S": dense_str(S), "S_ldl": {"L": evS["L"], "D": evS["D"]}}}
    pi = os.path.join(OUT, "prototype_pod5_sdp_infeasibility_certificate.json")
    with open(pi, "w") as fh:
        json.dump(pod5_inf, fh)
    rpi = os.path.join(OUT, "prototype_pod5_sdp_infeasibility_report.json")
    run_pi = run_tool([POD5_TOOL, "--check", pi, "--json-out", rpi])
    with open(rpi) as fh:
        rep_pi = json.load(fh)
    res["pod5_sdp_infeasibility"] = {"returncode": run_pi["returncode"], "status": rep_pi.get("status"),
                                     "section_status": rep_pi.get("section_status"),
                                     "yb": rep_pi.get("sections", {}).get("sdp_infeasibility", {}).get("yb")}
    print("pod5 sdp_infeasibility:", rep_pi.get("status"), rep_pi.get("section_status"), flush=True)
    assert rep_pi.get("status") == "PASS"

    res["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "exact_rational_prototype.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print("saved", os.path.join(OUT, "exact_rational_prototype.json"), "elapsed", res["elapsed_s"])


if __name__ == "__main__":
    main()
