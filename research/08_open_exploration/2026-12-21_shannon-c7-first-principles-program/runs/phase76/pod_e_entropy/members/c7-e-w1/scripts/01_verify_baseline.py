#!/usr/bin/env python3
r"""01_verify_baseline.py -- exact verification of the Phase76 starting n21
D7633 record (`R_phi` Decimal70 0.96067973174180403964..., rank 7,
pivots [0,1,2,3,4,5,13], hitting bad 0/823542, D=7633).

The candidate rows are parsed from PHASE76_BRIEF.md line 7 (authority) and
checked against every evaluator in the copied Phase74 stack plus the
independent Phase73 w3 `own_lib` implementation (zero shared code).
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
BRIEF = HERE.parents[2] / "PHASE76_BRIEF.md"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "audit"))
import n21_lib as L  # noqa: E402
import tensor_lib as TL  # noqa: E402
import p74_lib as M  # noqa: E402
import own_lib as OL  # noqa: E402

BASE_RPHI_DEC = ("0.96067973174180403964111214082381870084142968471843804018002044747"
                 "0052")
RECORDED = {
    "R_phi": 0.9606797317418048,
    "R2": 0.6198393001165323,
    "R_J": 0.43623425454101294,
    "R_full": -0.4941434901343822,
    "HminusL": 2.058242447593175,
    "Ea": 7.539485984017253,
    "target": 4.43972136265206,
    "C_full": 0.01934003706397179,
    "Z": 7.832192218161073,
}


def rref_kernel_enum(R, chunk=400000):
    rr = L.rref_mod7(R)
    R2, piv = rr
    rk, n = R2.shape
    free = [c for c in range(n) if c not in piv]
    F = len(free)
    total = 3 ** F
    coef = R2[:, free].astype(np.int64)
    rows = []
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        Xf = np.empty((en - st, F), dtype=np.int64)
        t = idx.copy()
        for j in range(F):
            Xf[:, j] = (t % 3) - 1
            t //= 3
        pv = (-(Xf @ coef.T)) % 7
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if not ok.any():
            continue
        X = np.zeros((int(ok.sum()), n), dtype=np.int8)
        pv_ok = pv[ok]
        pv_signed = np.where(pv_ok == 6, -1, pv_ok).astype(np.int8)
        for i, c in enumerate(piv):
            X[:, c] = pv_signed[:, i]
        X[:, free] = Xf[ok].astype(np.int8)
        rows.append(X)
    De = np.vstack(rows) if rows else np.zeros((0, n), dtype=np.int8)
    return np.where(De == -1, 6, De).astype(np.int8)


def main():
    t0 = time.time()
    checks = []

    def chk(cid, ok, detail=""):
        checks.append({"id": cid, "pass": bool(ok), "detail": str(detail)})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)

    brief = BRIEF.read_text()
    K = np.array(json.loads(re.findall(r"`(\[\[.*?\]\])`", brief)[0]),
                 dtype=np.int64) % 7
    chk("rows_from_brief_7x21", K.shape == (7, 21), str(K.shape))
    chk("rows_equal_p74_lib_baseline", np.array_equal(K, M.ORDERED_BASELINE))
    M.install_fast_buildD()
    rr = L.rref_mod7(K)
    chk("rref_rank7", rr is not None)
    R, piv = rr
    chk("input_is_canonical_rref", np.array_equal(R, K))
    chk("pivots_0_1_2_3_4_5_13", tuple(piv) == (0, 1, 2, 3, 4, 5, 13), str(piv))

    bad_staged = L.hitting_bad(R)
    chk("staged_hitting_bad0", bad_staged == 0, f"bad={bad_staged}")
    brute = L.full_hitting_bad_brute(R)
    chk("int16_brute_hitting_bad0_of_823542",
        brute["bad"] == 0 and brute["nonzero_total"] == 823542,
        json.dumps(brute))
    hb = OL.hitting_brute(K)
    chk("own_lib_hitting_brute_bad0",
        hb["bad"] == 0, json.dumps({k: int(hb[k]) for k in
                                   ("n_nonzero_codewords", "bad")}))

    # ---- D via three builders ----
    Dfast, wtfast = M.buildD_fast(R)
    Dn, wtn = L.buildD(R)
    Dold, wtold = OL.mitm_D(K, return_weights=True)
    Dold_sym = np.where(Dold == -1, 6, Dold).astype(np.int8)
    sf = set(map(tuple, Dfast.tolist()))
    sn = set(map(tuple, Dn.tolist()))
    so = set(map(tuple, Dold_sym.tolist()))
    chk("D_size_7633", len(sf) == 7633, f"|D_fast|={len(sf)}")
    chk("buildD_fast_equals_n21_buildD", sf == sn and
        {tuple(d): int(w) for d, w in zip(Dfast.tolist(), wtfast.tolist())} ==
        {tuple(d): int(w) for d, w in zip(Dn.tolist(), wtn.tolist())})
    chk("own_lib_mitm_D_equals_n21_set", sf == so,
        f"|own|={len(so)} symdiff={len(sf ^ so)}")
    chk("own_lib_mitm_weights_match",
        {tuple(d): int(w) for d, w in zip(Dold_sym.tolist(), wtold.tolist())} ==
        {tuple(d): int(w) for d, w in zip(Dfast.tolist(), wtfast.tolist())})
    chk("D_rows_in_kernel", not np.any((Dfast.astype(np.int64) @ R.T) % 7))
    chk("D_symbols_subset_0_1_6", bool(np.all((Dfast == 0) | (Dfast == 1) |
                                              (Dfast == 6))))
    chk("D_weights_equal_hamming", np.array_equal(wtfast, (Dfast != 0).sum(axis=1)))
    t = time.time()
    De = rref_kernel_enum(R)
    t_enum = time.time() - t
    chk("D_enum_3pow14_equals_mitm",
        set(map(tuple, De.tolist())) == sf, f"enum_sec={t_enum:.2f}")

    # ---- stats via four implementations ----
    st = L.stats_from_D(Dn, wtn)
    Ds = np.where(Dn == 6, -1, Dn).astype(np.int8)
    st_np = TL.trie_stats_np(Ds, wtn, 21)
    st_ref = TL.trie_stats_ref(Ds, wtn, 21)
    st_old = OL.trie_float(Dold)
    keymap = [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"),
              ("R_full", "R_full"), ("E_a", "Ea"), ("target", "target"),
              ("C_full", "C_full"), ("Z", "Z")]
    md_np = max(abs(st[a] - st_np[b]) for a, b in keymap)
    md_ref = max(abs(st[a] - st_ref[b]) for a, b in keymap)
    md_old = max(abs(st[a] - st_old[b]) for a, b in keymap)
    chk("stats_fast_equals_tensorlib_np", md_np < 1e-10, f"maxdiff={md_np:.3e}")
    chk("stats_fast_equals_scalar_ref", md_ref < 1e-10, f"maxdiff={md_ref:.3e}")
    chk("stats_fast_equals_own_lib", md_old < 1e-10, f"maxdiff={md_old:.3e}")
    chk("D_size_stats_equals_7633", st["D"] == 7633, str(st["D"]))
    for k, target in RECORDED.items():
        sk = {"HminusL": "Z", "Ea": "E_a"}.get(k, k)
        val = float(np.log(st["Z"])) if k == "HminusL" else st[sk]
        chk(f"recorded_{k}", abs(val - target) < 2e-13,
            f"got={val!r} recorded={target!r} diff={val - target:.3e}")
    chk("HminusL_equals_lnZ_identity",
        abs(float(np.log(st["Z"])) - RECORDED["HminusL"]) < 2e-13,
        f"lnZ={np.log(st['Z'])!r} recorded={RECORDED['HminusL']!r}")
    chk("R_phi_positive_far_above_n9",
        st["R_phi"] > 0.429682791149, f"R_phi={st['R_phi']!r}")
    chk("R2_positive", st["R2"] > 0.0, f"R2={st['R2']!r}")

    # ---- Decimal80 independent recomputation ----
    getcontext_prec = 90
    td = OL.trie_decimal(Dold, prec=getcontext_prec)
    dec = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
              "Z", "C_full"):
        dec[k] = format(td[k], ".70g")
    chk("Decimal80_R_phi_matches_brief70",
        dec["R_phi"].startswith(BASE_RPHI_DEC[:60]),
        f"got={dec['R_phi']}")
    chk("Decimal80_R_phi_beats_baseline_threshold",
        abs(float(td["R_phi"]) - RECORDED["R_phi"]) < 3e-15,
        f"dec_float={float(td['R_phi'])!r}")

    seed = {
        "label": "phase76_w1_seed_n21_D7633",
        "K": [[int(x) for x in row] for row in R.tolist()],
        "rank": 7, "pivots": [int(x) for x in piv],
        "hit_bad": 0, "nonzero_total": 823542, "D": int(st["D"]),
        "R_phi": st["R_phi"], "R2": st["R2"], "R_J": st["R_J"],
        "R_full": st["R_full"], "HminusL": float(np.log(st["Z"])),
        "E_a": st["E_a"], "target": st["target"], "C_full": st["C_full"],
        "Z": st["Z"],
    }
    L.save_json(OUT / "seed_D7633.json", seed)
    all_pass = all(c["pass"] for c in checks)
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "checks": checks, "n_checks": len(checks),
        "n_pass": sum(1 for c in checks if c["pass"]),
        "all_pass": all_pass, "seed": seed,
        "stats_float": {**{k: float(st[k]) for k in
                           ("R_phi", "R2", "R_J", "R_full", "E_a",
                            "target", "C_full", "Z", "D")},
                        "HminusL": float(np.log(st["Z"]))},
        "stats_decimal80": dec,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    L.save_json(OUT / "01_baseline_verification.json", out)
    print(f"DONE all_pass={all_pass} {out['n_pass']}/{out['n_checks']} "
          f"R_phi={st['R_phi']!r} R2={st['R2']!r} D={st['D']} pivots={list(piv)} "
          f"elapsed={out['elapsed_sec']}s", flush=True)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
