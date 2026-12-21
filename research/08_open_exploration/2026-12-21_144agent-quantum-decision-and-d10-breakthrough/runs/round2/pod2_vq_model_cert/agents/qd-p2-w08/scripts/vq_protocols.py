#!/usr/bin/env python3
"""Exact protocol constructions and first-principles full-space localizer checks
for the V_Q-strengthened degree-4 clique-localizer falsification test.

Protocol (CLMW / unrestricted ensemble form; same as VQ_MODEL_INTERFACE.md):
  H >= 0, Tr H = 1; A_i^u >= 0 for i=0..m-1, u in Z7^2 (u = 7*x + y);
  sum_u A_i^u = H for every i;
  A_i^u A_j^v = 0 for i != j and u ~ v (u=v or C7-strong-square adjacent).
Normalized trace tau(X) = Tr(X)/d, d = local matrix dimension.
Word space W = span{1} U {A_{j,x}}, dim = 1 + 49 m.
For self-adjoint X,Y: L_{XY}[w,w'] = tau(w^dag X Y w') = Gram of {X w} vs {Y w}.
Strengthened localizers checked here (full space, no symmetry reduction):
  K_0   = [[L_{H^2}, L_{H B_0}], [L_{B_0 H}, L_{B_0^2}]]
  K_V   = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]]
  L_{(H-V_Q)^2}, L_{V_Q^2}, L_{B_i^2} (all i), L_{H^2}
where B_i = B_i(Q0) = sum_{u in Q0} A_i^u, V_Q = sum_i B_i, Q0={(0,0),(0,1),(1,0),(1,1)}.
Also evaluates the KNOWN-INVALID L_{R_Q}, R_Q=H-V_Q, as a negative control.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = (ROOT / "research/08_open_exploration/"
            "2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
AGENT_DIR = CAMPAIGN / "runs/round2/pod2_vq_model_cert/agents/qd-p2-w08"
OUTPUTS = AGENT_DIR / "outputs"
PRIOR = (ROOT / "research/08_open_exploration/"
         "2026-12-21_144agent-lower-and-quantum-breakthrough")
PRIOR_COMMON = PRIOR / "runs/round2/pod4_lower_round2/common"
if str(PRIOR_COMMON) not in sys.path:
    sys.path.insert(0, str(PRIOR_COMMON))
import c7sq  # noqa: E402

R1_POD2 = CAMPAIGN / "runs/round1/pod2_quantum_lower/agents"
Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
Q0_IDX = [x * 7 + y for (x, y) in Q0]
W7 = np.exp(2j * np.pi / 7.0)


def vid(x, y):
    return x * 7 + y


def is_confusable_uv(u, v):
    x1, y1 = divmod(int(u), 7)
    x2, y2 = divmod(int(v), 7)
    return (min((x1 - x2) % 7, (x2 - x1) % 7) <= 1 and
            min((y1 - y2) % 7, (y2 - y1) % 7) <= 1)


CONF_PAIRS = [(u, v) for u in range(49) for v in range(49)
              if is_confusable_uv(u, v)]
assert len(CONF_PAIRS) == 49 * 9


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (np.floating, float)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (complex, np.complexfloating)):
        return {"re": float(np.real(o)), "im": float(np.imag(o))}
    return o


def save_json(name, obj):
    OUTPUTS.mkdir(parents=True, exist_ok=True)
    p = OUTPUTS / name
    with open(p, "w") as f:
        json.dump(_jsonable(obj), f, indent=2, sort_keys=True)
    return p


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha_arr(a):
    c = np.ascontiguousarray(a)
    return {"shape": list(c.shape), "dtype": str(c.dtype),
            "sha256": hashlib.sha256(c.tobytes()).hexdigest()}


# ---------------------------------------------------------------------------
# protocol loaders / constructors
# ---------------------------------------------------------------------------
def _from_npz(path, name, source_note):
    with np.load(path) as z:
        rho = np.asarray(z["rho"], dtype=np.complex128)
        eff = np.asarray(z["effects"], dtype=np.complex128)
    return {"name": name, "H": rho, "A": eff, "source": source_note,
            "source_path": str(path)}


def load_w20_controls():
    base = R1_POD2 / "qd-p2-w20/outputs/arrays"
    out = []
    out.append(_from_npz(base / "control_m10_rank1.npz", "m10_rank1_w20",
                         "Round-1 w20 exact classical rank-1 m=10 control"))
    out.append(_from_npz(base / "control_m10_rank7.npz", "m10_rank7_w20",
                         "Round-1 w20 exact commuting projective rank-7 m=10 control"))
    return out


def load_w21_controls():
    base = R1_POD2 / "qd-p2-w21/outputs/tests"
    out = []
    out.append(_from_npz(base / "control_m2_rank1_planted.npz",
                         "m2_rank1_planted_w21",
                         "Round-1 w21 exact planted rank-1 m=2 control"))
    out.append(_from_npz(base / "control_m2_rank2.npz", "m2_rank2_w21",
                         "Round-1 w21 exact commuting projective rank-2 m=2 control"))
    out.append(_from_npz(base / "control_m10_classical.npz",
                         "m10_classical_w21",
                         "Round-1 w21 exact classical rank-1 m=10 control"))
    return out


def make_m2_nonuniform_exact():
    """Explicit m=2 full protocol from DEFINITIONS.md (scaled so Tr H=1).

    H=[[1/2,1/4],[1/4,1/2]]; message 0 at (0,0)=diag(3/8,0) and (3,3)=H-that;
    message 1 at (0,1)=diag(0,3/8) and (3,5)=H-that.
    V_{Q0}=diag(3/8,3/8), H-V_{Q0} indefinite (eigs 3/8,-1/8).
    """
    H = np.array([[0.5, 0.25], [0.25, 0.5]], dtype=np.complex128)
    A = np.zeros((2, 49, 2, 2), dtype=np.complex128)
    P0 = np.array([[0.375, 0.0], [0.0, 0.0]], dtype=np.complex128)
    P1 = np.array([[0.0, 0.0], [0.0, 0.375]], dtype=np.complex128)
    A[0, vid(0, 0)] = P0
    A[0, vid(3, 3)] = H - P0
    A[1, vid(0, 1)] = P1
    A[1, vid(3, 5)] = H - P1
    return {"name": "m2_nonuniform_exact", "H": H, "A": A,
            "source": "DEFINITIONS.md m=2 non-uniform counterexample (scaled Tr H=1)",
            "source_path": "PRIOR upper lq-p4u-w06 notes/DEFINITIONS.md"}


def make_m3_nonuniform_exact():
    """m=3 extension of the non-uniform m=2 protocol: add message 2 supported
    at (1,4) with effect H (that vertex is non-confusable with all four
    support vertices of messages 0,1)."""
    p = make_m2_nonuniform_exact()
    H = p["H"]
    A = np.zeros((3, 49, 2, 2), dtype=np.complex128)
    A[:2] = p["A"]
    A[2, vid(1, 4)] = H
    p2 = {"name": "m3_nonuniform_exact", "H": H, "A": A,
          "source": "m=3 extension of DEFINITIONS.md m=2 counterexample; msg 2 at (1,4)=H",
          "source_path": "constructed here"}
    return p2


def make_m3_weyl_orbit():
    """Exact m=3 Weyl/Z7^2-orbit protocol at d=7.

    H = I_7/7; A_i^{x,y} = (1/49) |e_{a_i+x}><e_{a_i+x}|, a=(0,2,4),
    x=u//7, y=u%7.  (D_{x,y}=X^x Z^y shifts e_b -> omega^{y b} e_{b+x};
    twirl of B_i=(1/49)|e_{a_i}><e_{a_i}| gives H=I/7.)
    Message differences 2,2,4 mod 7 avoid {-1,0,1} so cross products vanish.
    """
    H = np.eye(7, dtype=np.complex128) / 7.0
    A = np.zeros((3, 49, 7, 7), dtype=np.complex128)
    amps = [0, 2, 4]
    for i, a0 in enumerate(amps):
        for u in range(49):
            x, y = divmod(u, 7)
            b = (a0 + x) % 7
            E = np.zeros(7, dtype=np.complex128)
            E[b] = 1.0
            A[i, u] = (1.0 / 49.0) * np.outer(E, E.conj())
    return {"name": "m3_weyl_orbit_diag", "H": H, "A": A,
            "source": "constructed here: Z7^2 Weyl orbit m=3, rank-one projectors",
            "source_path": "constructed here"}


def build_weyl_D(t=(1, 1), n=7):
    w = np.exp(2j * np.pi / n)
    X = np.zeros((n, n), dtype=np.complex128)
    for k in range(n):
        X[(k + 1) % n, k] = 1.0
    Z = np.diag(w ** np.arange(n)).astype(np.complex128)
    a, b = t
    return np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b)


def make_m3_weyl_orbit_Dt(t=(1, 1)):
    """Conjugate the m=3 Weyl-orbit protocol by the Weyl displacement D_t.
    H=I/7 invariant; effects non-commuting with cyclotomic entries."""
    p = make_m3_weyl_orbit()
    D = build_weyl_D(t)
    H = D @ p["H"] @ D.conj().T
    A = np.einsum("ab,ijbc,dc->ijad", D, p["A"], D.conj())
    return {"name": "m3_weyl_orbit_D%s%s" % t, "H": H, "A": A,
            "source": "constructed here: D_t conjugation of m=3 Weyl orbit, t=%s" % (t,),
            "source_path": "constructed here", "D_t": D}


def haar_unitary(d, seed=20261221):
    rng = np.random.default_rng(seed)
    Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Q, R = np.linalg.qr(Z)
    ph = np.diag(R)
    ph = ph / np.abs(ph)
    Q = Q * ph.conj()[None, :]
    return Q


def make_m10_directsum_all():
    """Direct sum of w20 rank7 and rank1 m=10 controls (rescaling H trace):
    H = (H7 (+) H1)/2, A_i^u = (A7_i^u (+) A1_i^u)/2.  m=10, d=8, non-uniform H.
    """
    w20 = load_w20_controls()
    r7 = [p for p in w20 if p["name"] == "m10_rank7_w20"][0]
    r1 = [p for p in w20 if p["name"] == "m10_rank1_w20"][0]
    d = r7["H"].shape[0] + r1["H"].shape[0]
    H = np.zeros((d, d), dtype=np.complex128)
    H[:7, :7] = r7["H"]
    H[7:, 7:] = r1["H"]
    A = np.zeros((10, 49, d, d), dtype=np.complex128)
    A[:, :, :7, :7] = r7["A"]
    A[:, :, 7:, 7:] = r1["A"]
    H *= 0.5
    A *= 0.5
    return {"name": "m10_directsum_r7_plus_r1", "H": H, "A": A,
            "source": "direct sum (H7 (+) H1)/2 of w20 m=10 rank7 and rank1 controls",
            "source_path": "constructed from Round-1 w20 arrays"}


def conjugate_protocol(p, U, name_suffix="_haarU"):
    H = U @ p["H"] @ U.conj().T
    A = np.einsum("ab,ijbc,dc->ijad", U, p["A"], U.conj())
    q = dict(p)
    q["name"] = p["name"] + name_suffix
    q["H"] = H
    q["A"] = A
    q["source"] = p["source"] + " ; globally conjugated by Haar/random unitary"
    q["U"] = U
    return q


def all_protocols():
    out = []
    out += load_w20_controls()
    out += load_w21_controls()
    out.append(make_m2_nonuniform_exact())
    out.append(make_m3_nonuniform_exact())
    out.append(make_m3_weyl_orbit())
    out.append(make_m3_weyl_orbit_Dt((1, 1)))
    out.append(make_m3_weyl_orbit_Dt((0, 1)))
    ds = make_m10_directsum_all()
    out.append(ds)
    out.append(conjugate_protocol(ds, haar_unitary(8, seed=20261222)))
    out.append(conjugate_protocol(
        [p for p in load_w20_controls() if p["name"] == "m10_rank7_w20"][0],
        haar_unitary(7, seed=20261223)))
    return out


# ---------------------------------------------------------------------------
# protocol verification and localizer matrices
# ---------------------------------------------------------------------------
def herm_err(X):
    return float(np.max(np.abs(X - X.conj().T))) if X.size else 0.0


def min_eig_herm(X):
    H = 0.5 * (X + X.conj().T)
    return float(np.min(eigvalsh(H, check_finite=False))) if X.size else 0.0


def verify_protocol(p, tol=1e-12):
    H = p["H"]
    A = p["A"]
    m, nv, d, d2 = A.shape
    assert nv == 49 and d == d2 and H.shape == (d, d)
    hh = herm_err(H)
    ha = max(herm_err(A[i, u]) for i in range(m) for u in range(49))
    minH = min_eig_herm(H)
    minA = min(min_eig_herm(A[i, u]) for i in range(m) for u in range(49))
    traceH = complex(np.trace(H))
    # sum_u A_i^u = H
    sum_res = max(float(np.max(np.abs(A[i].sum(axis=0) - H)))
                  for i in range(m))
    # cross products on confusable pairs
    worst_cross = 0.0
    worst_at = None
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in CONF_PAIRS:
                P = A[i, u] @ A[j, v]
                nrm = float(np.linalg.norm(P))
                if nrm > worst_cross:
                    worst_cross = nrm
                    worst_at = [i, j, u, v]
    # also verify with pinned c7sq.verify_ensemble (rho=H, betas=A)
    try:
        vr = c7sq.verify_ensemble(H, A)
        cm = {k: vr[k] for k in ("residual_metric", "sum_residual",
                                 "cross_product_fro_max", "min_eig_rho",
                                 "min_eig_beta", "feasible_numeric_1e-12")}
    except Exception as e:  # noqa: BLE001
        cm = {"error": repr(e)}
    ok = (hh <= tol and ha <= tol and minH >= -tol and minA >= -tol and
          abs(traceH - 1.0) <= tol and sum_res <= tol and worst_cross <= tol)
    return {
        "name": p["name"], "m": int(m), "d": int(d),
        "source": p["source"],
        "hermiticity_H": hh, "hermiticity_A_max": ha,
        "min_eig_H": minH, "min_eig_A": minA,
        "Tr_H": [float(traceH.real), float(traceH.imag)],
        "trace_minus_1_abs": float(abs(traceH - 1.0)),
        "sum_residual_max": sum_res,
        "cross_product_fro_max": worst_cross,
        "worst_cross_at_i_j_u_v": worst_at,
        "exact_protocol_numeric_tol_1e-12": bool(ok),
        "pinned_c7sq_verify_ensemble": cm,
    }


def build_word_ops(p):
    """Wops shape (nW,d,d): Wops[0]=I, Wops[1+i*49+u]=A[i,u]."""
    H = p["H"]
    A = p["A"]
    m, nv, d, _ = A.shape
    nW = 1 + m * nv
    Wops = np.empty((nW, d, d), dtype=np.complex128)
    Wops[0] = np.eye(d, dtype=np.complex128)
    Wops[1:] = A.reshape(m * nv, d, d)
    return Wops


def gram_of(X, Wops, d):
    """L_P[w,w']=tau(w^dag P^2 w') = Gram of {P w} for P=X.
    Also works for X non-Hermitian (Gram of {Xw}) but tau(w^dag X^dag X w')."""
    Z = np.einsum("ab,wbc->wac", X, Wops).reshape(Wops.shape[0], d * d)
    G = (Z.conj() @ Z.T) / d
    return 0.5 * (G + G.conj().T)


def cross_gram(X, Y, Wops, d):
    """L_{X^dag Y}[w,w']=tau(w^dag X^dag Y w') (assumes tau tracial -> Hermitian
    when X,Y Hermitian with appropriate conjugate block)."""
    ZX = np.einsum("ab,wbc->wac", X, Wops).reshape(Wops.shape[0], d * d)
    ZY = np.einsum("ab,wbc->wac", Y, Wops).reshape(Wops.shape[0], d * d)
    return (ZX.conj() @ ZY.T) / d


def localizers_fullspace(p):
    """Build all strengthened localizer matrices from first principles."""
    H = np.asarray(p["H"], dtype=np.complex128)
    A = np.asarray(p["A"], dtype=np.complex128)
    m, nv, d, _ = A.shape
    Wops = build_word_ops(p)
    nW = Wops.shape[0]
    B = np.stack([A[i, Q0_IDX].sum(axis=0) for i in range(m)], axis=0)  # (m,d,d)
    VQ = B.sum(axis=0)
    RQ = H - VQ
    # Gram blocks
    H2 = gram_of(H, Wops, d)
    HV = cross_gram(H, VQ, Wops, d)
    V2 = gram_of(VQ, Wops, d)
    KV = np.block([[H2, HV], [HV.conj().T, V2]])
    KV = 0.5 * (KV + KV.conj().T)
    HB0 = cross_gram(H, B[0], Wops, d)
    B02 = gram_of(B[0], Wops, d)
    K0 = np.block([[H2, HB0], [HB0.conj().T, B02]])
    K0 = 0.5 * (K0 + K0.conj().T)
    # all K_i (for completeness)
    Ki = {}
    for i in range(m):
        HBi = cross_gram(H, B[i], Wops, d)
        Bi2 = gram_of(B[i], Wops, d)
        Kmat = np.block([[H2, HBi], [HBi.conj().T, Bi2]])
        Ki[i] = 0.5 * (Kmat + Kmat.conj().T)
    # L_{B_i^2} for all i
    LB2 = {i: gram_of(B[i], Wops, d) for i in range(m)}
    # L_{V_Q^2}
    LV2 = gram_of(VQ, Wops, d)
    # L_{(H-V_Q)^2}: Gram of {R_Q w} (valid because R_Q Hermitian even if indefinite)
    LRQ2 = gram_of(RQ, Wops, d)
    # INVALID L_{R_Q}: matrix tau(w^dag R_Q w') = cross_gram? tau(w^dag R w')
    # = (1/d) Tr(W_a^dag R W_b); implement directly.
    LRQ = cross_gram(np.eye(d, dtype=np.complex128), RQ, Wops, d)
    # tau(w^dag R w') = (1/d)<w_a, R w_b>; cross_gram(I,R) gives
    # <I w_a, R w_b>/d = Tr(w_a^dag R w_b)/d. Yes.
    # sums identity: sum_i L_{B_i^2} == L_{V_Q^2} because B_i B_j=0
    sum_LB2 = sum(LB2[i] for i in range(m))
    # compression identity: L_{(H-V_Q)^2} == [I,-I] K_V [I;-I]
    sz = nW
    compress = (np.block([[np.eye(sz), -np.eye(sz)]])
                @ KV @ np.block([[np.eye(sz)], [-np.eye(sz)]]))
    eigs = {
        "K0": eigvalsh(K0, check_finite=False),
        "KV": eigvalsh(KV, check_finite=False),
        "L_H2": eigvalsh(H2, check_finite=False),
        "L_VQ2": eigvalsh(LV2, check_finite=False),
        "L_RQ2": eigvalsh(LRQ2, check_finite=False),
        "L_RQ_invalid": eigvalsh(0.5 * (LRQ + LRQ.conj().T), check_finite=False),
    }
    for i in range(m):
        eigs["L_B%d2" % i] = eigvalsh(LB2[i], check_finite=False)
        eigs["K%d" % i] = eigvalsh(Ki[i], check_finite=False)
    res = {
        "name": p["name"], "m": int(m), "d": int(d), "word_dim": int(nW),
        "K_block_dim": int(2 * nW),
        "eigs": eigs,
        "min_eigs": {k: float(v[0]) for k, v in eigs.items()},
        "L_B2_sum_vs_L_VQ2_max_abs_diff":
            float(np.max(np.abs(sum_LB2 - LV2))),
        "L_RQ2_vs_compression_KV_max_abs_diff":
            float(np.max(np.abs(LRQ2 - compress))),
        "hermiticity_KV": herm_err(KV),
        "hermiticity_K0": herm_err(K0),
        "hermiticity_L_RQ2": herm_err(LRQ2),
        "VQ_equals_H_max_abs": float(np.max(np.abs(VQ - H))),
        "R_Q_min_eig": min_eig_herm(RQ),
        "V_Q_min_eig": min_eig_herm(VQ),
        "B_i_min_eigs": [min_eig_herm(B[i]) for i in range(m)],
    }
    return res
