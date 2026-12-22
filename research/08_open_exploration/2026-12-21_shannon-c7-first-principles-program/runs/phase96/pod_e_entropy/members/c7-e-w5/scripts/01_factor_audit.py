#!/usr/bin/env python3
"""Phase 96 c7-e-w5: independent factor audit, exact Z(s) constancy proof,
full-syndrome count DP, fast coset engine validation and the 7 scalar
cosets of t* for A=n12 and A=n21.

Writes outputs/ptc_phase96_factor_audit.json and
outputs/ptc_phase96_coset_cache.json.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import p96_lib as M  # noqa: E402
import audit_lib as L  # noqa: E402
import dec_fast as F  # noqa: E402
import p95_lib as P95  # noqa: E402

PREC = 230
CHECKS = []
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name
          + ((" | " + str(detail)[:260]) if detail else ""), flush=True)


def main():
    getcontext().prec = PREC + 30
    print("=" * 100)
    print("Phase 96 c7-e-w5 factor / Z-constancy / coset-engine audit")
    print("started", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), flush=True)
    print("=" * 100, flush=True)

    fac = M.get_factors()
    expected = {
        "n3": (1, [0]), "n6": (2, [0, 1]), "n9": (3, [0, 2, 4]),
        "n12": (4, [0, 1, 2, 3]), "n15": (5, [0, 1, 2, 5, 9]),
        "n18": (6, [0, 1, 2, 3, 5, 9]), "n21": (7, [0, 1, 2, 3, 4, 7, 11]),
        "n24": (8, [0, 1, 2, 3, 4, 7, 11, 21]),
        "n27": (9, [0, 1, 2, 3, 5, 9, 18, 20, 22]),
        "n30": (10, [0, 2, 4, 5, 9, 10, 11, 12, 13, 20]),
    }
    for name, (er, ep) in expected.items():
        f = fac[name]
        chk(f"factor_{name}_rank_pivots",
            f["rank"] == er and f["pivots"] == ep,
            f"rank={f['rank']} piv={f['pivots']} key={f['key16']}")
    # known pinned RREF keys from Phase95 audit
    pinned_keys = {"n21": "61df7b3f3aced81b" if False else None,
                   "n30": "d267cbd65cbf2497"}
    chk("n30_pinned_key_matches_phase95", fac["n30"]["key16"] == "d267cbd65cbf2497",
        fac["n30"]["key16"])

    # ---------------- factor hitting ----------------
    hit = {}
    for name in ("n3", "n6", "n9", "n12", "n15", "n18", "n21", "n24"):
        R = fac[name]["K_rref"]
        h = P95.hitting_full(R)
        hit[name] = h
        chk(f"factor_{name}_hitting_full_bad0",
            h["bad_nonzero"] == 0, f"bad={h['bad_nonzero']}/{h['nonzero_words']}")
        print(f"  [{name}] hit {h['hit_nonzero']}/{h['nonzero_words']} "
              f"({time.time()-T0:.1f}s)", flush=True)
    # factor proof for n27, n30
    chk("factor_n27_hitting_factor_proof",
        hit["n18"]["bad_nonzero"] == 0 and hit["n9"]["bad_nonzero"] == 0,
        "blockdiag(K18,K9): a!=0 -> aK18 hit; a=0,b!=0 -> bK9 hit")
    chk("factor_n30_hitting_factor_proof",
        hit["n21"]["bad_nonzero"] == 0 and hit["n9"]["bad_nonzero"] == 0,
        "[[U,K21],[K9,0]]: a!=0 -> aK21 hit last21; a=0,b!=0 -> bK9 hit first9")
    rng = np.random.default_rng(9601)
    for name in ("n27", "n30"):
        R = np.array(fac[name]["K_rref"], dtype=np.int64)
        co = rng.integers(0, 7, size=(20000, R.shape[0]))
        co[~np.any(co, axis=1), 0] = 1
        V = (co @ R) % 7
        badn = int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))
        chk(f"factor_{name}_hitting_random20000", badn == 0, f"bad={badn}")

    # ---------------- D sets ----------------
    D, cos30, codes30 = M.build_D_sets(fac)
    expD = {"n3": 3, "n6": 11, "n9": 47, "n12": 153, "n15": 563,
            "n18": 2069, "n21": 7721, "n24": 23163, "n27": 97243,
            "n30": 355543}
    for name, sz in expD.items():
        chk(f"D_{name}_size", len(D[name]) == sz, len(D[name]))
        v = L.D_valid(fac[name]["K_rref"], D[name])
        chk(f"D_{name}_valid", v["all_valid"], json.dumps(v))
    d30_dig = L.D_digest_lex(D["n30"])
    chk("D_n30_digest_matches_phase95_pinned",
        d30_dig == "e4940adf60cb58d2ecd210037235c29a6b0fb619b699c8cb4612a0d7efa02aa8",
        d30_dig)
    chk("D_n30_cosets_0_p_m_sizes",
        len(cos30["zero"]) == 7721 and len(cos30["plus"]) == 7517
        and len(cos30["minus"]) == 7517,
        (len(cos30["zero"]), len(cos30["plus"]), len(cos30["minus"])))

    # ---------------- Z(s) constancy (exact integer DP) ----------------
    z_info = {}
    getcontext().prec = PREC + 25
    pi, cosv, u_dec, ln1u = L.dec_constants(PREC + 25)
    for name in ("n3", "n6", "n9", "n12", "n15", "n18", "n21"):
        tr, mx, eq = M.z_triple_dp(fac[name]["K_rref"])
        zd = M.z_decimal(tr, u_dec, prec=PREC)
        z_info[name] = {"triple": list(tr), "max_abs_coeff": mx,
                        "all_syndromes_equal": eq, "Z_decimal230": M.fmt(zd)}
        chk(f"Z_constancy_{name}_all_syndromes_exact", eq,
            f"triple={tr} max={mx}")
        # cross-check zero-coset Z from independent Decimal trie
        D0 = D[name]
        td = F.trie_decimal_fast(D0, prec=PREC)
        diff = abs(zd - td["Z"])
        ok = diff < Decimal(10) ** (-(PREC - 12))
        chk(f"Z_constancy_{name}_matches_zero_coset_Decimal", ok,
            f"|diff|={M.fmt(diff)[:40]}")
        z_info[name]["Z_zero_trie_decimal230"] = M.fmt(td["Z"])
        z_info[name]["Z_diff"] = M.fmt(diff)[:60]
        print(f"  [Z {name}] triple={tr} max={mx} diff={M.fmt(diff)[:22]} "
              f"({time.time()-T0:.1f}s)", flush=True)

    # ---------------- counts DP / coset engines ----------------
    cnt_info = {}
    eng12 = M.N12CosetEngine(fac["n12"]["K_rref"])
    cnt12 = M.counts_dp(fac["n12"]["K_rref"])
    chk("counts_n12_sum_3pow12", int(cnt12.sum()) == 3 ** 12, int(cnt12.sum()))
    ok12 = True
    for code in range(7 ** 4):
        rows, _ = eng12.coset_from_code(code)
        if len(rows) != int(cnt12[code]):
            ok12 = False
            break
    chk("counts_n12_matches_engine_all_2401", ok12,
        f"min={int(cnt12.min())} max={int(cnt12.max())}")
    cnt_info["n12"] = {"sum": int(cnt12.sum()), "min": int(cnt12.min()),
                       "max": int(cnt12.max()),
                       "count0": int(cnt12[0])}

    eng21 = M.N21CosetEngine(fac["n21"]["K_rref"])
    cnt21 = M.counts_dp(fac["n21"]["K_rref"])
    chk("counts_n21_sum_3pow21", int(cnt21.sum()) == 3 ** 21, int(cnt21.sum()))
    chk("counts_n21_known_cosets",
        int(cnt21[0]) == 7721
        and int(cnt21[int(M.encode7([[0, 0, 3, 0, 0, 6, 0]])[0])]) == 7517
        and int(cnt21[int(M.encode7([[0, 0, 4, 0, 0, 1, 0]])[0])]) == 7517,
        f"c0={int(cnt21[0])}")
    rng = np.random.default_rng(9602)
    codes_rand = rng.choice(np.arange(7 ** 7), size=25, replace=False)
    ok21 = True
    for code in codes_rand.tolist():
        rows, _ = eng21.coset_from_code(code)
        if len(rows) != int(cnt21[code]):
            ok21 = False
            print("   mismatch", code, len(rows), int(cnt21[code]), flush=True)
            break
    chk("counts_n21_matches_engine_25_random_cosets", ok21,
        f"min={int(cnt21.min())} max={int(cnt21.max())}")
    cnt_info["n21"] = {"sum": int(cnt21.sum()), "min": int(cnt21.min()),
                       "max": int(cnt21.max()),
                       "count0": int(cnt21[0]),
                       "count_tstar": int(cnt21[100989]),
                       "count_neg_tstar": int(cnt21[17003])}

    # ---------------- scalar cosets of t* and exact metrics ----------------
    cache = M.CosetCache(OUT / "ptc_phase96_coset_cache.json")
    coset_out = {"n12": {}, "n21": {}}
    tstars = {"n21": np.array(P95.TSTAR, dtype=np.int64) % 7,
              "n12": np.array([0, 0, 0, 5], dtype=np.int64)}
    for name, eng in (("n12", eng12), ("n21", eng21)):
        t = tstars[name]
        codes = []
        for c in range(7):
            vec = (c * t) % 7
            code = int(M.encode7(vec.reshape(1, -1))[0])
            codes.append(code)
        coset_out[name]["scalar_codes"] = codes
        for c, code in enumerate(codes):
            m = M.get_coset_metrics(cache, eng, name, code, prec=PREC)
            cache.save()
            coset_out[name][str(c)] = {
                "code": int(code), "size": int(m["size"]),
                "R_phi": M.fmt(m["R_phi"]),
                "R2": M.fmt(m["R2"]), "R_J": M.fmt(m["R_J"]),
                "R_full": M.fmt(m["R_full"]), "Ea": M.fmt(m["Ea"]),
                "target": M.fmt(m["target_ln"]), "Z": M.fmt(m["Z"]),
                "C_full": M.fmt(m["C_full"]),
                "float_R_phi": m["float"]["R_phi"],
                "float_R2": m["float"]["R2"],
            }
            print(f"  [{name} c={c} code={code}] size={m['size']} "
                  f"Rphi={M.fmt(m['R_phi'])[:44]} "
                  f"R2={M.fmt(m['R2'])[:24]} ({time.time()-T0:.1f}s)", flush=True)
        m0 = M.metrics_from_jsonable(cache.get(name, codes[0], PREC))
        chk(f"coset_{name}_zero_matches_D_trie",
            abs(m0["R_phi"] - F.trie_decimal_fast(D[name], prec=PREC)["R_phi"])
            < Decimal(10) ** (-(PREC - 10)))
        # compare with Phase95 w5 audit values
        p95 = json.loads((ROOT.parents[3] / "phase95" / "pod_e_entropy" / "members" /
                          "c7-e-w5" / "outputs" /
                          "ptc_phase95_single_column_audit.json").read_text())
        pref = p95["A_cosets"][name]
        cls_map = {"zero": 0, "plus": 1, "minus": 6}
        for cls, cidx in cls_map.items():
            code = codes[cidx]
            mc = M.get_coset_metrics(cache, eng, name, code, prec=PREC)
            chk(f"coset_{name}_{cls}_Rphi_matches_phase95_audit",
                M.fmt(mc["R_phi"])[:180] == pref[cls]["R_phi_decimal230"][:180],
                "180-digit prefix")
            chk(f"coset_{name}_{cls}_R2_matches_phase95_audit",
                M.fmt(mc["R2"])[:180] == pref[cls]["R2_decimal230"][:180],
                "180-digit prefix")

    # compare scalar float Rphi against w1 Phase95 spectrum arrays
    spec_base = ROOT.parents[3] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs"
    spec_checks = {}
    for name in ("n12", "n21"):
        arr = np.load(spec_base / f"spectrum_{name}_Rphi.npy") if name == "n12" else \
            np.load(spec_base / "spectrum_n21_Rphi.npy")
        codes = coset_out[name]["scalar_codes"]
        vals = [float(arr[c]) for c in codes]
        own = [coset_out[name][str(c)]["float_R_phi"] for c in range(7)]
        mx = max(abs(a - b) for a, b in zip(vals, own))
        spec_checks[name] = {"w1_vals": vals, "own_vals": own, "max_abs_diff": mx}
        chk(f"coset_{name}_scalar_spectrum_matches_w1_phase95",
            mx <= 1e-9, f"maxdiff={mx:.3e}")
    # n21 scalar table: only c=+-1 below baseline
    z21 = float(M.metrics_from_jsonable(cache.get("n21", 0, PREC))["R_phi"])
    sc21 = [float(coset_out["n21"][str(c)]["float_R_phi"]) for c in range(7)]
    chk("n21_only_pm1_below_baseline",
        all(sc21[c] > z21 for c in (2, 3, 4, 5))
        and sc21[1] < z21 and sc21[6] < z21,
        [round(x - z21, 9) for x in sc21])
    z12 = float(M.metrics_from_jsonable(cache.get("n12", 0, PREC))["R_phi"])
    sc12 = [float(coset_out["n12"][str(c)]["float_R_phi"]) for c in range(7)]
    chk("n12_only_pm1_below_baseline",
        all(sc12[c] > z12 for c in (2, 3, 4, 5))
        and sc12[1] < z12 and sc12[6] < z12,
        [round(x - z12, 9) for x in sc12])

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase96_factor_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "verdict": "PASS" if not fail else "FAIL",
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "checks": CHECKS,
        "factors": {k: {kk: vv for kk, vv in v.items() if kk != "K"}
                    for k, v in fac.items()},
        "hitting": hit,
        "Z_constancy": z_info,
        "counts": cnt_info,
        "cosets": coset_out,
        "spectrum_checks": spec_checks,
    }
    (OUT / "ptc_phase96_factor_audit.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"FACTOR AUDIT: {out['verdict']} {out['checks_passed']}/{out['checks_total']} "
          f"failed={out['checks_failed']} wall={out['wall_seconds']}s")
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
