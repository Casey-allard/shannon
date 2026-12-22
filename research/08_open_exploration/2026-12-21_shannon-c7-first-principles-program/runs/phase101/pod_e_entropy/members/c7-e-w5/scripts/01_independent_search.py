#!/usr/bin/env python3
"""p101-w5: independent canonical-pair build + hillclimb over linear functionals
on W for B=n21,n24new,n30new.  Objective p_+ = sum over pairs with l(z) in {1,6}
of q=2u^w/Z.  Deterministic seeds 1010501/2/3; writes only under member dir."""
import sys, json, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_lib as A

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(exist_ok=True)

def build_pairs(tag):
    B = A.load(tag)
    D = B["D"]; wt = B["wt"]; piv = B["piv"]; Z = B["Z"]; u = A.U
    z = D[:, piv]
    # canonicalize rows up to sign: zero row kept separately; pairs -> one rep
    seen = set(); zs = []
    for i in range(len(z)):
        row = tuple(int(x) for x in z[i])
        neg = tuple((7 - x) % 7 for x in row)
        if all(x == 0 for x in row):
            zs.append((i, row)); continue
        key = min(row, neg)
        if key in seen:
            continue
        seen.add(key); zs.append((i, key))
    idx = np.array([i for i, _ in zs], dtype=np.int64)
    Zp = np.array([k for _, k in zs], dtype=np.int64)
    assert len(idx) == B["npairs"] + 1, (len(idx), B["npairs"])
    q = (2.0 * u ** wt[idx].astype(np.float64)) / Z
    # zero row weight0 => q should be 2/Z; fix: handle zero row weight contribution = 1/Z
    zero_mask = (Zp == 0).all(axis=1)
    assert zero_mask.sum() == 1
    q[zero_mask] = 1.0 / Z
    qsum = float(q.sum())
    assert abs(qsum - 1.0) < 1e-12, qsum
    return dict(z=Zp.astype(np.int8), wt=wt[idx].astype(np.int16), q=q, zero=zero_mask,
                d=B["dim"], Z=Z, npairs=B["npairs"])

def pplus_of(z, q, zero, t):
    r = (z.astype(np.int64) @ t) % 7
    # zero vector has r=0 never counts; q over nonzero rows with r in {1,6}
    return float(q[(r == 1) | (r == 6)].sum())

def hill(z64, q, d, seed, seconds=50.0, nrestarts=200):
    rng = np.random.default_rng(seed)
    q32 = q  # float64
    best = (-1.0, None)
    t0 = time.time(); nstart = 0; sweep_total = 0
    while time.time() - t0 < seconds and nstart < nrestarts:
        nstart += 1
        if nstart % 3 == 0:
            t = np.zeros(d, dtype=np.int64); t[rng.integers(d)] = int(rng.integers(1, 7))
            for _ in range(int(rng.integers(1, d + 1))):
                t[rng.integers(d)] = int(rng.integers(0, 7))
        else:
            t = rng.integers(0, 7, size=d, dtype=np.int64)
        V = (z64 @ t) % 7
        cur = float(q[(V == 1) | (V == 6)].sum())
        for sweep in range(80):
            improved = False; sweep_total += 1
            for j in range(d):
                col = z64[:, j]; bests = cur; bestc = 0
                for c in range(1, 7):
                    Vc = (V + c * col) % 7
                    sc = float(q[(Vc == 1) | (Vc == 6)].sum())
                    if sc > bests + 1e-16:
                        bests = sc; bestc = c
                if bestc:
                    cur = bests; t[j] = (t[j] + bestc) % 7
                    V = (V + bestc * col) % 7; improved = True
            if not improved:
                break
        if cur > best[0]:
            best = (cur, t.copy())
    return best, nstart, sweep_total

def main():
    rep = {}
    for tag, seed in zip(A.TAGS, [1010501, 1010502, 1010503]):
        t0 = time.time()
        P = build_pairs(tag)
        z64 = P["z"].astype(np.int64) % 7
        # validate zero row q and base distributions
        zq = float(P["q"].sum())
        res = [A.distribution(tag, np.eye(P["d"], dtype=np.int64)[j])["p_plus"] for j in range(P["d"])]
        jmax = int(np.argmax(res))
        best, ns, sw = hill(z64, P["q"], P["d"], seed, seconds=45.0)
        tbest = best[1].tolist()
        d_exact = A.distribution(tag, np.array(tbest), exact=True)
        rep[tag] = dict(d=P["d"], npairs=int(P["npairs"]), Z=P["Z"], qsum=zq,
                        wt_hist={int(a): int(b) for a, b in zip(*np.unique(P["wt"], return_counts=True))},
                        coord_pplus=[float(x) for x in res], coord_argmax=jmax,
                        hill_best=float(best[0]), hill_t=tbest, starts=ns, sweeps=sw,
                        hill_exact_p_plus=d_exact["p_plus"],
                        hill_exact_p=d_exact["p"], hill_exact_p2=d_exact["p2"], hill_exact_p3=d_exact["p3"],
                        elapsed=round(time.time() - t0, 2))
        print(tag, 'd', P["d"], 'npairs', P["npairs"], 'coord max', res[jmax], 'hill best', best[0],
              't', tbest, 'starts', ns, 'sec', round(time.time() - t0, 1), flush=True)
    (OUT / "01_independent_search.json").write_text(json.dumps(rep, indent=1))

if __name__ == "__main__":
    main()
