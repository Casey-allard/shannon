#!/usr/bin/env python3
"""p95-w2: cross-check spectra vs w1; independently rebuild + validate the
current n30 record (the global optimum of the F2 search in 02) and the
current n27 baseline blockdiag.

Checks: rank/pivots; explicit D distinct rows + kernel; D size = 355543;
factor hitting h21/h9 (which proves hitting of Knew by the triangular case
split); float direct trie vs coset-additive formula; Decimal coset-additive
Rphi/R2; full direct hitting scan via the Phase94 C helper (optional argv).
"""
from __future__ import annotations
import json, sys, time, subprocess, shutil
from pathlib import Path
import numpy as np
from decimal import Decimal, getcontext

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib95 as L

OUT = HERE.parent / "outputs"
WORK = HERE.parent / "work"
MEMBER = HERE.parent
P95 = MEMBER.parent
W1 = P95 / "c7-e-w1" / "outputs"
W1P94 = L.ROOT_RUNS / "phase94" / "pod_e_entropy" / "members" / "c7-e-w1"
FREE = [1, 3, 5, 6, 7, 8]


def enc_rows(V):
    V = np.asarray(V, dtype=np.int64) % 7
    key = np.zeros(V.shape[0], dtype=np.int64)
    p = 1
    for i in range(V.shape[1]):
        key += V[:, i] * p
        p *= 7
    return key


def crosscheck():
    out = {}
    pairs = [("18", "spectrum18_Rphi.npy", "Rphi"),
             ("21", "spectrum_n21_Rphi.npy", "Rphi"),
             ("12", "spectrum_n12_Rphi.npy", "Rphi"),
             ("15", "spectrum_n15_Rphi.npy", "Rphi"),
             ("9", "spectrum_n9_Rphi.npy", "Rphi")]
    for nm, fn, key in pairs:
        p = W1 / fn
        if not p.exists():
            out[nm] = {"exists": False}
            continue
        w1 = np.load(p).astype(np.float64).ravel()
        mine = np.load(WORK / f"spec_{nm}.npz")[key].astype(np.float64)
        d = np.abs(w1 - mine)
        out[nm] = dict(exists=True, n=int(mine.size), w1_n=int(w1.size),
                       max_abs_diff=float(d.max()), mean_abs_diff=float(d.mean()),
                       argmax_diff=int(d.argmax()),
                       mine_at_argmax=float(mine[int(d.argmax())]),
                       w1_at_argmax=float(w1[int(d.argmax())]))
        print(f"crosscheck n{nm} vs w1: n={mine.size} max|diff|={d.max():.3e} at {int(d.argmax())}", flush=True)
    # phase94 w1 R21_spec
    p94 = W1P94 / "work" / "R21_spec.npy"
    if p94.exists():
        w = np.load(p94).astype(np.float64).ravel()
        mine = np.load(WORK / "spec_21.npz")["Rphi"].astype(np.float64)
        d = np.abs(w - mine)
        out["21_p94w1"] = dict(exists=True, max_abs_diff=float(d.max()),
                               mine_at_argmax=float(mine[int(d.argmax())]),
                               w1_at_argmax=float(w[int(d.argmax())]))
        print(f"crosscheck n21 vs Phase94 w1 R21_spec: max|diff|={d.max():.3e}", flush=True)
    return out


def hitting_ok(K):
    """All nonzero s in F7^r have some column with s.K[:,j] in {3,4}."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    N = 7 ** r
    bad = 0
    chunk = 200000
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        codes = np.arange(s, e, dtype=np.int64)
        S = np.empty((e - s, r), dtype=np.int64)
        k = codes.copy()
        for i in range(r):
            S[:, i] = k % 7
            k //= 7
        V = (S @ K) % 7
        ok = ((V == 3) | (V == 4)).any(axis=1)
        if s == 0:
            ok[0] = True
        bad += int((~ok).sum())
    return bad


def dec_str(x, digits=70):
    return format(x, f'.{digits}f')


def main():
    t0 = time.time()
    res = dict(start=time.time())
    res["crosscheck_vs_w1"] = crosscheck()

    # ---------- rebuild the F2 optimal n30 candidate ----------
    tstar = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
    U = np.zeros((7, 9), dtype=np.int64)
    U[:, 5] = (-tstar) % 7
    Knew = np.zeros((10, 30), dtype=np.int64)
    Knew[:7, :9] = U; Knew[:7, 9:] = L.K21
    Knew[7:, :9] = L.K9
    Rr, piv = L.BASE.rref_mod7(Knew)
    rk, pv = L.rank_mod7(Knew)
    print("Knew rank", rk, "piv", pv, flush=True)
    res["Knew"] = dict(rows=Knew.tolist(), rank=int(rk), pivots=[int(x) for x in pv],
                       U5=U[:, 5].tolist(), tstar=tstar.tolist())

    # w1 candidate RREF comparison (Phase94 w1 work/candidate_rows.json)
    w1c = W1P94 / "work" / "candidate_rows.json"
    if w1c.exists():
        j = json.loads(w1c.read_text())
        try:
            A, pv2 = L.BASE.rref_mod7(np.array(j["RREF"], dtype=np.int64) % 7)
            res["w1_candidate_rref_equal"] = bool(np.array_equal(A, Rr) and [int(x) for x in pv2] == [int(x) for x in piv])
            res["w1_candidate_K_equal"] = bool(np.array_equal(np.array(j["K"], dtype=np.int64) % 7, Knew))
            res["w1_candidate_pivots"] = j.get("pivots")
        except Exception as e:
            res["w1_candidate_cmp_err"] = str(e)

    # ---------- D9 ----------
    D9, wt9, meta9 = L.baseline_D("9")
    u = L.U1
    w9 = u ** wt9.astype(np.float64)
    Z9 = float(w9.sum())
    p9 = w9 / Z9
    y5 = D9[:, 5].astype(np.int64)
    mask0 = y5 == 0; maskp = y5 == 1; maskm = y5 == -1
    p0 = float(p9[mask0].sum()); pp = float(p9[maskp].sum()); pm = float(p9[maskm].sum())
    print(f"D9: n={len(D9)} wt_hist={L.hist_dict(wt9)} Z9={Z9:.15f} p0={p0:.12f} p+={pp:.12f} p-={pm:.12f}", flush=True)

    # ---------- cosets of K21 ----------
    eng = L.CosetEngine(L.K21)
    tgt = {"zero": np.zeros(7, dtype=np.int64), "plus": tstar, "minus": (-tstar) % 7}
    cos = {}
    for nm, t in tgt.items():
        rows, wt = eng.coset(t)
        st = L.BASE.trie_stats(rows, wt)
        cos[nm] = (rows, wt, st)
        print(f"coset21 {nm}: size={len(rows)} Rphi={st['R_phi']:.15f} R2={st['R2']:.15f} Ea={st['Ea']:.12f}", flush=True)

    # ---------- explicit D_new (y-first), validate ----------
    parts = []; wts = []
    for nm, t, mask in (("zero", tgt["zero"], mask0), ("plus", tgt["plus"], maskp), ("minus", tgt["minus"], maskm)):
        rowsX, wtX, st = cos[nm]
        ys = D9[mask]
        wty = wt9[mask].astype(np.int32)
        m = len(ys)
        blk = np.empty((m * len(rowsX), 30), dtype=np.int8)
        blk[:, :9] = np.repeat(ys, len(rowsX), axis=0)
        blk[:, 9:] = np.tile(rowsX, (m, 1))
        parts.append(blk)
        wts.append((np.repeat(wty, len(rowsX)) + np.tile(wtX.astype(np.int32), m)).astype(np.int16))
    D = np.concatenate(parts); WT = np.concatenate(wts)
    print("D_new built rows", len(D), "unique...", flush=True)
    # uniqueness via encoded rows
    uniq = np.unique(D, axis=0)
    # kernel check chunked
    kern_bad = 0
    for s in range(0, len(D), 50000):
        e = min(len(D), s + 50000)
        V = (D[s:e].astype(np.int64) @ Knew.T) % 7
        kern_bad += int((V != 0).any(axis=1).sum())
    print("D_new distinct", len(uniq), "kernel_bad", kern_bad, "wt_hist", L.hist_dict(WT), flush=True)

    # direct float stats on full D_new (y-first order)
    stD = L.BASE.trie_stats(D, WT)
    print("direct D_new stats:", {k: round(float(stD[k]), 15) for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "Z")}, flush=True)
    # direct stats D9
    st9 = L.BASE.trie_stats(D9, wt9)
    add_phi = st9["R_phi"] + p0 * cos["zero"][2]["R_phi"] + pp * cos["plus"][2]["R_phi"] + pm * cos["minus"][2]["R_phi"]
    add_R2 = st9["R2"] + p0 * cos["zero"][2]["R2"] + pp * cos["plus"][2]["R2"] + pm * cos["minus"][2]["R2"]
    print(f"additive Rphi={add_phi:.15f} direct={stD['R_phi']:.15f} diff={add_phi-stD['R_phi']:.2e}", flush=True)
    print(f"additive R2={add_R2:.15f} direct={stD['R2']:.15f} diff={add_R2-stD['R2']:.2e}", flush=True)

    # ---------- factor hitting ----------
    bad21 = hitting_ok(L.K21)
    bad9 = hitting_ok(L.K9)
    print("hitting factor bad: n21", bad21, "n9", bad9, "=> Knew hitting by triangular case split", flush=True)
    # direct full hitting scan (optional, using Phase94 w1 C helper)
    csrc = W1P94 / "scripts" / "hitting_scan_n30.c"
    cbin = WORK / "hitting_scan_n30"
    Ktxt = WORK / "Knew_raw.txt"
    np.savetxt(Ktxt, Knew, fmt="%d")
    direct_hit = None
    if csrc.exists():
        t1 = time.time()
        cc = subprocess.run(["clang", "-O3", "-pthread", "-o", str(cbin), str(csrc)],
                            capture_output=True, text=True)
        if cc.returncode == 0:
            rr = subprocess.run([str(cbin), str(Ktxt), "8"], capture_output=True, text=True)
            print("direct hitting C scan:", rr.stdout.strip(), "err", rr.stderr.strip()[:200],
                  "sec", round(time.time() - t1, 1), flush=True)
            direct_hit = rr.stdout.strip()
            try:
                cbin.unlink()
            except Exception:
                pass
        else:
            print("clang failed:", cc.stderr[:300], flush=True)

    # ---------- Decimal coset-additive validation ----------
    PREC = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    print(f"Decimal validation prec={PREC} (D9 + 3 cosets)...", flush=True)
    t1 = time.time()
    d9 = L.BASE.trie_decimal(D9, wt9, prec=PREC)
    print("  D9 decimal sec", round(time.time() - t1, 1), flush=True)
    dcos = {}
    for nm in ("zero", "plus", "minus"):
        t2 = time.time()
        rowsX, wtX, _ = cos[nm]
        d = L.BASE.trie_decimal(rowsX, wtX, prec=PREC)
        dcos[nm] = d
        print(f"  coset {nm} decimal sec {time.time()-t2:.1f} Rphi {dec_str(d['R_phi'], min(55,PREC))[:70]}", flush=True)
    # decimal p9 weights
    u1, ln1u = L.BASE.decimal_constants(PREC + 5)
    getcontext().prec = PREC + 20
    powu = [Decimal(1)]
    for _ in range(30):
        powu.append(powu[-1] * u1)
    wd9 = [powu[int(k)] for k in wt9]
    Zd = sum(wd9, Decimal(0))
    P0 = sum((wd9[i] for i in range(len(D9)) if y5[i] == 0), Decimal(0)) / Zd
    Pp = sum((wd9[i] for i in range(len(D9)) if y5[i] == 1), Decimal(0)) / Zd
    Pm = sum((wd9[i] for i in range(len(D9)) if y5[i] == -1), Decimal(0)) / Zd
    Rphi_d = d9["R_phi"] + P0 * dcos["zero"]["R_phi"] + Pp * dcos["plus"]["R_phi"] + Pm * dcos["minus"]["R_phi"]
    R2_d = d9["R2"] + P0 * dcos["zero"]["R2"] + Pp * dcos["plus"]["R2"] + Pm * dcos["minus"]["R2"]
    # R_J is NOT additive over blocks; not recomputed here (full-trie only).
    # R_full: Cfull_total = sum_y p9(y)^2 Cfull21(t_y); Ea_total additive.
    Pw = [wd9[i] / Zd for i in range(len(D9))]
    q0 = sum((Pw[i] * Pw[i] for i in range(len(D9)) if y5[i] == 0), Decimal(0))
    qp = sum((Pw[i] * Pw[i] for i in range(len(D9)) if y5[i] == 1), Decimal(0))
    qm = sum((Pw[i] * Pw[i] for i in range(len(D9)) if y5[i] == -1), Decimal(0))
    Cfull_tot = q0 * dcos["zero"]["C_full"] + qp * dcos["plus"]["C_full"] + qm * dcos["minus"]["C_full"]
    Ea_tot = d9["Ea"] + P0 * dcos["zero"]["Ea"] + Pp * dcos["plus"]["Ea"] + Pm * dcos["minus"]["Ea"]
    target_tot = Ea_tot * ln1u
    Rfull_d = -Cfull_tot.ln() - target_tot
    RJ_d = None
    print("DECIMAL Rphi:", dec_str(Rphi_d, PREC), flush=True)
    print("DECIMAL R2  :", dec_str(R2_d, PREC), flush=True)
    expected_rphi = "1.365633219567450054111526131447831309342704772765494516826427521211847346856622"
    expected_r2 = "0.756864098830163511350240949342598714724486021605236537051072362727437438798250"
    got_rphi = dec_str(Rphi_d, PREC)
    got_r2 = dec_str(R2_d, PREC)
    res.update(dict(
        D9=dict(n=len(D9), wt_hist=L.hist_dict(wt9), Z9=Z9, p0=p0, pplus=pp, pminus=pm,
                Rphi=float(st9["R_phi"]), R2=float(st9["R2"])),
        cosets21={nm: dict(size=int(len(cos[nm][0])), Rphi=float(cos[nm][2]["R_phi"]),
                           R2=float(cos[nm][2]["R2"]), Ea=float(cos[nm][2]["Ea"]),
                           Rfull=float(cos[nm][2]["R_full"])) for nm in ("zero", "plus", "minus")},
        D_new=dict(size=int(len(D)), distinct=int(len(uniq)), kernel_bad=int(kern_bad),
                   wt_hist=L.hist_dict(WT),
                   size_formula="11*7721 + 18*7517 + 18*7517 = 355543",
                   matches_formula=bool(len(D) == 11 * 7721 + 36 * 7517)),
        direct_float={k: float(stD[k]) for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "Z", "target", "C_full")},
        additive_float=dict(Rphi=float(add_phi), R2=float(add_R2)),
        additive_vs_direct=dict(Rphi=float(add_phi - stD["R_phi"]), R2=float(add_R2 - stD["R2"])),
        hitting=dict(n21_bad=int(bad21), n9_bad=int(bad9), factor_ok=bool(bad21 == 0 and bad9 == 0),
                     direct_scan=direct_hit),
        decimal=dict(prec=PREC, Rphi=got_rphi, R2=got_r2,
                     RJ=None, Rfull=dec_str(Rfull_d, PREC),
                     matches_phase94_rphi_prefix=bool(got_rphi.startswith(expected_rphi[:min(len(expected_rphi), PREC - 2)])),
                     matches_phase94_r2_prefix=bool(got_r2.startswith(expected_r2[:min(len(expected_r2), PREC - 2)])),
                     sec=round(time.time() - t1, 1)),
        sec=round(time.time() - t0, 1),
    ))
    (OUT / "04_validate_record.json").write_text(json.dumps(res, indent=1))
    print("saved outputs/04_validate_record.json sec", res["sec"], flush=True)


if __name__ == "__main__":
    main()
