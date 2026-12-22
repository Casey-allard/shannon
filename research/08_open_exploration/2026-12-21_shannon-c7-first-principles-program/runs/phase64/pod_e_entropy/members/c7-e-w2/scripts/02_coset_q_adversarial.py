#!/usr/bin/env python3
"""Adversarial coset-probability (q in Delta_343) check at n=9 (u1).

For an n=9 rank-3 plane K, H-periodic densities are
    p_q(x) = q_{Kx} / |H|,   |H| = 7^6,  q in Delta_343.
Every q in Delta_343 is a P9 face point; q=delta_0 is the uniform-on-H crystal.
The exact conditional row at syndrome t is
    K_t(d) = q_{t+Kd} u1^{wt(d)} / Z_t,  d in {0,+1,-1}^9,
and the exact X-syndrome/trie average gives EH = H(Y|X), target, R2, R_phi.
For stationary p_q,
    H(p_q) = 6 ln 7 + H(q),   I_q = I(X;Y) = H(p_q) - H(Y|X).
Because I_q <= H(p_q) <= 6 ln 7 + H(q), dense q without exact trie
evaluation are bounded using the exact H(q).

We independently re-evaluate Phase-48 q points:
  - all 1026 two-coset mixtures q=(1-t)delta_0 + t delta_g,
  - 20 sparse random 3-support q,
  - all-343 vertices (one checked, all equivalent),
  - dense uniform q (bound),
  - Phase-48 w4 dense Dirichlet/perturb points (bound; RNG reproduced).
"""
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
MEM = HERE.parents[1]
PROG = HERE.parents[6]
sys.path.insert(0, str(HERE.parent))
from iq_eval import LN1U, LN7, phi, rank_mod7, u1  # noqa: E402

OUT = MEM / "outputs"

PLANES = {
    "C1_n9Rphimin": [[1, 0, 4, 3, 5, 1, 0, 6, 0],
                     [0, 1, 2, 0, 0, 4, 0, 5, 3],
                     [0, 0, 0, 0, 0, 0, 1, 2, 3]],
    "C2_n9best": [[1, 0, 1, 2, 4, 1, 0, 0, 6],
                  [0, 1, 2, 3, 2, 5, 0, 1, 3],
                  [0, 0, 0, 0, 0, 0, 1, 2, 3]],
    "C3_localRphi444": [[1, 0, 0, 4, 5, 2, 4, 4, 6],
                        [0, 1, 0, 2, 4, 0, 6, 0, 6],
                        [0, 0, 1, 0, 0, 0, 4, 0, 5]],
}


class QuotientEval:
    def __init__(self, K):
        self.K = np.array(K, dtype=np.int64) % 7
        self.rank = rank_mod7(K)
        assert self.rank == 3
        # all offsets in {0,+1,-1}^9
        offs = np.array(list(itertools.product((0, 1, -1), repeat=9)), dtype=np.int64)
        wt = np.sum(offs != 0, axis=1).astype(np.int64)
        self.offs = offs
        self.wt = wt
        self.W = np.array([u1 ** int(w) for w in wt], dtype=float)
        syn = (offs.reshape(-1, 9) % 7) @ self.K.T % 7
        self.syn = syn.astype(np.int64)
        self.code = syn[:, 0] * 49 + syn[:, 1] * 7 + syn[:, 2]
        self.by_s = [[] for _ in range(343)]
        self.Wsum = np.zeros(343)
        for i in range(len(offs)):
            s = int(self.code[i])
            self.by_s[s].append((tuple(int(x) for x in offs[i]), float(self.W[i])))
            self.Wsum[s] += self.W[i]
        self.coords = np.array([(c // 49, (c // 7) % 7, c % 7) for c in range(343)], dtype=np.int64)
        self.addidx = np.zeros((343, 343), dtype=np.int32)
        for s in range(343):
            s0, s1, s2 = int(s // 49), int((s // 7) % 7), int(s % 7)
            # Phase-48 shift convention: qt[u] = q[u - s] (vertex shifts are
            # translation equivalent, so only the sign of g relative to the
            # saved enumeration matters; this matches c1_coset.shift_q).
            self.addidx[s] = (((self.coords[:, 0] - s0) % 7) * 49
                              + ((self.coords[:, 1] - s1) % 7) * 7
                              + ((self.coords[:, 2] - s2) % 7))

    def cond(self, qt):
        """Trie stats for conditional row weights qt[s]*W_d / Z_t."""
        Z = float((qt * self.Wsum).sum())
        if Z <= 0:
            return None
        items = []
        for s, val in enumerate(qt):
            if val > 1e-16:
                for off, w in self.by_s[s]:
                    items.append((off, w * float(val)))
        n = 9
        EC = np.zeros(n)
        EL = np.zeros(n)
        EH = np.zeros(n)
        EP = np.zeros(n)

        def rec(its, depth, den):
            groups = {}
            for d, w in its:
                z = d[depth]
                g = groups.get(z)
                if g is None:
                    groups[z] = [w, [(d, w)]]
                else:
                    g[0] += w
                    g[1].append((d, w))
            mass = den / Z
            C = 0.0
            H = 0.0
            for z, (v, _) in groups.items():
                q = v / den
                C += q * q
                if q > 0:
                    H -= q * math.log(q)
            EC[depth] += mass * C
            EL[depth] += mass * (-math.log(C))
            EH[depth] += mass * H
            EP[depth] += mass * phi(C)
            if depth == n - 1:
                return
            for z, (v, sub) in groups.items():
                rec(sub, depth + 1, v)

        rec(items, 0, Z)
        Ea = sum(w * sum(1 for x in d if x != 0) for d, w in items) / Z
        target = Ea * LN1U
        Cfull = sum((w / Z) ** 2 for _, w in items)
        return {
            "EC": EC, "EL": EL, "EH": EH, "EP": EP,
            "Ea": float(Ea), "target": float(target), "C_full": float(Cfull),
            "R2": float(EL.sum() - target), "R_phi": float(EP.sum() - target),
            "R_J": float(np.sum(-np.log(EC)) - target),
            "R_full": float(-math.log(Cfull) - target),
            "HminusL": float(EH.sum() - target),
            "H_YX": float(EH.sum()),
        }

    def eval_q(self, q, exact=True):
        q = np.asarray(q, dtype=float)
        q = q / q.sum()
        Hq = float(-(q[q > 0] * np.log(q[q > 0])).sum())
        lp = (9 - 3) * LN7 + Hq  # H(p_q)
        rec = {"active": int(np.sum(q > 1e-14)), "H_q": Hq, "H_p": float(lp),
               "Iq_upper_entropy": float(lp), "exact": bool(exact)}
        if not exact:
            return rec
        active = [t for t in range(343) if q[t] > 1e-14]
        ECg = np.zeros(9)
        ELg = np.zeros(9)
        EHg = np.zeros(9)
        EPg = np.zeros(9)
        Eag = 0.0
        tg = 0.0
        Cfg = 0.0
        for t in active:
            qt = q[self.addidx[t]]
            r = self.cond(qt)
            if r is None:
                continue
            w = float(q[t])
            ECg += w * r["EC"]
            ELg += w * r["EL"]
            EHg += w * r["EH"]
            EPg += w * r["EP"]
            Eag += w * r["Ea"]
            tg += w * r["target"]
            Cfg += w * r["C_full"]
        rec.update({
            "Ea": float(Eag), "target": float(tg),
            "EH_sum": float(EHg.sum()),
            "R2": float(ELg.sum() - tg),
            "R_phi": float(EPg.sum() - tg),
            "R_J": float(np.sum(-np.log(ECg)) - tg),
            "R_full": float(-math.log(Cfg) - tg),
            "HminusL": float(EHg.sum() - tg),
            "I_q": float(lp - EHg.sum()),
            "Iq_over_Rphi": float((lp - EHg.sum()) / (EPg.sum() - tg)),
            "Rphi_over_Iq": float((EPg.sum() - tg) / (lp - EHg.sum())),
        })
        return rec


def entropy_q(q):
    q = np.asarray(q, dtype=float)
    q = q / q.sum()
    return float(-(q[q > 0] * np.log(q[q > 0])).sum())


def main():
    t0 = time.time()
    # load phase48 w1 sparse scan
    f1 = PROG / "runs/phase48/pod_e_entropy/members/c7-e-w1/outputs/sparse_q_scan.json"
    with open(f1, "r") as f:
        s48 = json.load(f)
    # load phase48 w4 dense coset opt
    f4 = PROG / "runs/phase48/pod_e_entropy/members/c7-e-w4/outputs/coset_opt.json"
    with open(f4, "r") as f:
        c48 = json.load(f)

    ev = {name: QuotientEval(K) for name, K in PLANES.items()}
    out = {"n": 9, "rank": 3, "H_size": 7 ** 6,
           "definition": "p_q(x)=q_{Kx}/7^6; H(p_q)=6ln7+H(q); I_q=H(p_q)-H(Y|X)",
           "planes": {}}

    # 1. baseline q=delta0 and a nonzero vertex for each plane
    base = {}
    for name, E in ev.items():
        q0 = np.zeros(343)
        q0[0] = 1.0
        r0 = E.eval_q(q0)
        base[name] = r0
        q1 = np.zeros(343)
        q1[1] = 1.0
        r1 = E.eval_q(q1)
        print(name, "delta0 Rphi", r0["R_phi"], "R2", r0["R2"],
              "Iq", r0["I_q"], "Iq/Rphi", r0["Iq_over_Rphi"],
              "| delta1 Rphi", r1["R_phi"], "Iq/Rphi", r1["Iq_over_Rphi"], flush=True)
    out["planes"]["baseline_delta0"] = {k: {kk: vv for kk, vv in v.items()
                                            if kk not in ("EC",)} for k, v in base.items()}

    # 2. two-coset mixtures from phase48 w1 (C1 plane)
    E1 = ev["C1_n9Rphimin"]
    mix_rows = s48["two_coset_mixtures"]["rows"]
    # precompute conditional stats for all 343 delta_t once: q=(1-t)d0+t dg
    # conditional row is mixture of rows t=0 and t=g in probability space;
    # just call eval_q (active=2) per row; ~4 ms each.
    mix_out = []
    max_delta = 0.0
    ratios = []
    for row in mix_rows:
        g = int(row["g"])
        t = float(row["t"])
        q = np.zeros(343)
        q[0] = 1.0 - t
        q[g] += t
        r = E1.eval_q(q)
        d_r2 = abs(r["R2"] - row["R2"])
        d_rp = abs(r["R_phi"] - row["R_phi"])
        d_rj = abs(r["R_J"] - row["RJ"])
        d_rf = abs(r["R_full"] - row["Rfull"])
        max_delta = max(max_delta, d_r2, d_rp, d_rj, d_rf)
        ratios.append(r["Iq_over_Rphi"])
        mix_out.append({"g": g, "t": t, "R2": r["R2"], "R_phi": r["R_phi"],
                        "R_J": r["R_J"], "R_full": r["R_full"],
                        "H_q": r["H_q"], "H_p": r["H_p"], "I_q": r["I_q"],
                        "Iq_over_Rphi": r["Iq_over_Rphi"],
                        "Rphi_over_Iq": r["Rphi_over_Iq"]})
    print("two-coset mixtures", len(mix_out), "wall", round(time.time() - t0, 2),
          "max|delta saved|", max_delta,
          "Iq/Rphi range", min(ratios), max(ratios), flush=True)
    out["two_coset_mixtures"] = {
        "count": len(mix_out), "max_abs_delta_vs_phase48_w1": max_delta,
        "Iq_over_Rphi_min": min(ratios), "Iq_over_Rphi_max": max(ratios),
        "R_phi_min": min(m["R_phi"] for m in mix_out),
        "R_phi_max": max(m["R_phi"] for m in mix_out),
        "rows": mix_out,
    }

    # 3. sparse random 3-support q from phase48 w1
    sp_rows = s48["random_sparse"]["rows"]
    sp_out = []
    for row in sp_rows:
        q = np.zeros(343)
        for s, w in zip(row["support"], row["weights"]):
            q[int(s)] += float(w)
        r = E1.eval_q(q)
        sp_out.append({"support": row["support"], "weights": row["weights"],
                       "R2": r["R2"], "R_phi": r["R_phi"],
                       "R_phi_saved": row["R_phi"], "H_q": r["H_q"], "I_q": r["I_q"],
                       "Iq_over_Rphi": r["Iq_over_Rphi"]})
    out["sparse_random_k3"] = {
        "count": len(sp_out),
        "Iq_over_Rphi_min": min(r["Iq_over_Rphi"] for r in sp_out),
        "Iq_over_Rphi_max": max(r["Iq_over_Rphi"] for r in sp_out),
        "R_phi_min": min(r["R_phi"] for r in sp_out),
        "max_abs_Rphi_delta": max(abs(r["R_phi"] - r["R_phi_saved"]) for r in sp_out),
        "rows": sp_out,
    }
    print("sparse random k=3", len(sp_out),
          "Iq/Rphi range", out["sparse_random_k3"]["Iq_over_Rphi_min"],
          out["sparse_random_k3"]["Iq_over_Rphi_max"],
          "maxdelta", out["sparse_random_k3"]["max_abs_Rphi_delta"], flush=True)

    # 4. dense Phase48-w4 points: reproduce RNG q to get exact H(q), use
    #    saved R_phi (Phase-48 grid-phi) and the rigorous entropy upper bound
    #    I_q <= 6 ln 7 + H(q).  Also include the uniform q exactly bounded.
    dense = {}
    for pname in PLANES:
        rec = c48["planes"][pname]
        rng = np.random.default_rng(20271201)
        ent = []
        for i, alpha in enumerate([0.1, 0.3, 1.0, 3.0]):
            q = rng.dirichlet(np.ones(343) * alpha)
            Hq = entropy_q(q)
            Rphi_saved = rec["dirichlet"][i]["R_phi"]
            ent.append({"kind": "dirichlet", "alpha": alpha,
                        "R_phi_saved_grid": Rphi_saved, "H_q": Hq,
                        "Iq_upper_entropy": 6 * LN7 + Hq,
                        "Iq_over_Rphi_upper_bound": (6 * LN7 + Hq) / Rphi_saved})
        for i, eps in enumerate([0.02, 0.05, 0.2]):
            r = rng.dirichlet(np.ones(343))
            q = (1.0 - eps) * np.eye(343)[0] + eps * r
            Hq = entropy_q(q)
            Rphi_saved = rec["perturb"][i]["R_phi"]
            ent.append({"kind": "perturb", "eps": eps,
                        "R_phi_saved_grid": Rphi_saved, "H_q": Hq,
                        "Iq_upper_entropy": 6 * LN7 + Hq,
                        "Iq_over_Rphi_upper_bound": (6 * LN7 + Hq) / Rphi_saved})
        # uniform q: exact H_q=ln343, saved Rphi from phase48 w1/w4
        Rphi_unif = rec["uniform_q"]["R_phi"]
        Hq_unif = math.log(343.0)
        ent.append({"kind": "uniform_q", "R_phi_saved_grid": Rphi_unif,
                    "H_q": Hq_unif, "Iq_upper_entropy": 6 * LN7 + Hq_unif,
                    "Iq_over_Rphi_upper_bound": (6 * LN7 + Hq_unif) / Rphi_unif})
        dense[pname] = ent
        print(pname, "dense upper-bound ratios:", [round(e["Iq_over_Rphi_upper_bound"], 3) for e in ent], flush=True)
    all_bounds = [e["Iq_over_Rphi_upper_bound"] for lst in dense.values() for e in lst]
    out["dense_phase48_w4"] = {"planes": dense,
                               "max_Iq_over_Rphi_upper_bound": max(all_bounds),
                               "min_R_phi_saved": min(e["R_phi_saved_grid"] for lst in dense.values() for e in lst)}

    out["summary"] = {
        "two_coset_Iq_over_Rphi_max": out["two_coset_mixtures"]["Iq_over_Rphi_max"],
        "sparse_k3_Iq_over_Rphi_max": out["sparse_random_k3"]["Iq_over_Rphi_max"],
        "dense_Iq_over_Rphi_upper_bound_max": out["dense_phase48_w4"]["max_Iq_over_Rphi_upper_bound"],
        "crystal_max_Iq_over_Rphi": 21.496772364552818,
        "all_nonvertex_below_crystal_max": bool(
            out["two_coset_mixtures"]["Iq_over_Rphi_max"] < 21.496772364552818
            and out["sparse_random_k3"]["Iq_over_Rphi_max"] < 21.496772364552818
            and out["dense_phase48_w4"]["max_Iq_over_Rphi_upper_bound"] < 21.496772364552818),
    }
    out["wall"] = time.time() - t0
    with open(OUT / "coset_q_adversarial.json", "w") as f:
        json.dump(out, f, indent=1)
    print("DONE wall", round(out["wall"], 2), flush=True)
    print(json.dumps(out["summary"], indent=1))


if __name__ == "__main__":
    main()
