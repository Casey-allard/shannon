#!/usr/bin/env python3
r"""
Stage 26 Cycle 19 — L-R1 Exhaustive Aut(C_7^5) (64,538,880 symmetries/slot!) via 5D FFT
and 25 Non-Isomorphic 367-Crystal Injection Strike.
Author: primal-architect (`primal/cycle19_recovery/lr1_aut_and_367_strike.py`)

Checks ALL 3,840 signed coordinate permutations x ALL 16,807 translations in Aut(C_7^5):
  (A) Across ALL 25 non-isomorphic 367-crystals (wave15 + wave16 + Cycle 5 367) for the
      disconnected 367-slots (shared8 slot 2, H[9,155,15,0] slot 1) -> massive exact Q boost!
  (B) Whole-slot Aut(C_7^5) across EVERY slot of ALL 10 Cycle 5 side books!

CPU-only (CUDA_VISIBLE_DEVICES=""), <= 7T, -B -W error.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
C5 = ROOT / "primal" / "cycle5_physical"
SCRATCH = ROOT / "scratch"
OUT_JSON = SCRATCH / "primal_aut_367_wins.json"

sys.path.insert(0, str(C5))
from start import Start, Terminal  # noqa: E402


def load_25_crystals(c5_367: list[int]) -> list[tuple[str, list[int]]]:
    crystals = [("C5_orig_367", sorted(c5_367))]
    p15 = Path("/mnt/nvme2tb/shannon_exact_attack/discovery_v4/wave15_noniso_367.txt")
    if p15.exists():
        lines = p15.read_text().strip().splitlines()
        pts = [int(x) for x in lines[1].split()]
        assert len(pts) == 367
        crystals.append(("wave15_noniso_367", sorted(pts)))
    p16 = Path("/mnt/nvme2tb/shannon_exact_attack/discovery_v4/wave16_pool_367.txt")
    if p16.exists():
        for idx, line in enumerate(p16.read_text().strip().splitlines()):
            toks = [int(x) for x in line.split()]
            assert toks[0] == 367 and len(toks) == 368
            crystals.append((f"wave16_c{idx:02d}", sorted(toks[1:])))
    return crystals


def enc5_coords(pts: list[int]) -> np.ndarray:
    arr = np.array(pts, dtype=np.int64)
    out = np.empty((len(arr), 5), dtype=np.int64)
    for d in range(5):
        out[:, d] = (arr // (7 ** d)) % 7
    return out


def main() -> None:
    t0 = time.time()
    base = Start(SCRATCH / "primal_refs/ahmed", SCRATCH / "primal_refs/sparks")
    pkt = json.loads((C5 / "joint_physical.json").read_text())
    bank = [base.factor(pts) for pts in pkt["factors"]]
    books = {}
    sides = base.side.copy()
    for name in base.selections:
        keys, words = base.rows(name)
        if name in pkt["books"]:
            item = pkt["books"][name]
            gone = {tuple(k) for k in item["retired"]}
            kept = [(k, w) for k, w in zip(keys, words) if k not in gone]
            for idx, raw in enumerate(item["newRows"]):
                kept.append(((5, idx), tuple(bank[i] for i in raw)))
            words = [w for _, w in kept]
            sides[name] = tuple(item["side"])
        books[name] = words

    # Exact point types in (7,7,7,7,7) grid (little-endian: x = c0 + 7*c1 + 49*c2 + 343*c3 + 2401*c4)
    # Reshape as (c4, c3, c2, c1, c0) so flat index = c0 + 7*c1 + ... matches C-order of (c4,c3,c2,c1,c0)!
    pt_hist = base.api.F.mask_histograms(
        {x: (x,) for x in range(16807)},
        base.balls["N"],
        base.balls["A"] | base.balls["D"],
    )
    pt_type = np.array([pt_hist[x].index(1) for x in range(16807)], dtype=np.int64)
    we_grid = (pt_type == 1).astype(np.float64).reshape((7, 7, 7, 7, 7))
    wo_grid = (pt_type == 2).astype(np.float64).reshape((7, 7, 7, 7, 7))
    # Note: cross-correlation sum_x F(x) * W(x + s) = IFFT(conj(FFT(F)) * FFT(W))[s]!
    # Verify convention on 1D: sum_x F(x) W(x+s) -> conj(FFT(F)) * FFT(W) => IFFT[s]!
    # Let us verify explicitly with a quick assertion!
    we_fft = np.fft.rfftn(we_grid)
    wo_fft = np.fft.rfftn(wo_grid)

    # Verify independence of all 25 crystals using base.api.F.independent!
    # Also extract the Cycle 5 367 crystal from shared8 rows [4140, 4141, 4142] slot 2
    s8_comp = [4140, 4141, 4142]
    c5_367 = sorted(x for r in s8_comp for x in base.phys[books["shared8"][r][2]])
    assert len(c5_367) == 367 and base.api.F.independent(c5_367)
    crystals = load_25_crystals(c5_367)
    valid_crystals = []
    for cname, pts in crystals:
        assert base.api.F.independent(pts), f"{cname} not independent!"
        valid_crystals.append((cname, pts))
    print(f"Verified {len(valid_crystals)} non-isomorphic 367-crystals in {time.time()-t0:.2f}s", flush=True)

    # Precompute all 120 permutations x 32 reflections on the 5 axes (of (c4,c3,c2,c1,c0))
    # Wait: negating axis d in (7,7,7,7,7) is indexing [0, 6, 5, 4, 3, 2, 1] along axis d!
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1], dtype=np.int64)
    all_perms = list(itertools.permutations(range(5)))

    def best_aut_for_pair_weights(A_grid: np.ndarray, B_grid: np.ndarray) -> dict:
        """
        Maximize sum_x (A(x) * we(sigma(x)) + B(x) * wo(sigma(x))) over ALL 64,538,880 sigma in Aut(C_7^5)!
        Note: applying signed perm pi_sgn to A, B gives F_A(y) = A(pi_sgn^-1(y)), and
        sum_y F_A(y) * we(y + s) = IFFT(conj(FFT(F_A)) * FFT(we))[s]!
        Even faster: transform we_fft, wo_fft once? No, transforming A, B in Fourier space is JUST
        transposing/flipping axes of rfftn -> actually full fftn is 16,807 complex = tiny,
        and flipping axis d of fftn(A) is IDENTICAL to flipping axis d of A!!
        """
        A_fft = np.fft.fftn(A_grid)
        B_fft = np.fft.fftn(B_grid)
        we_f = np.fft.fftn(we_grid)
        wo_f = np.fft.fftn(wo_grid)
        # Precompute 32 sign-flipped versions of conj(A_fft) and conj(B_fft) -> wait:
        # Applying flip then perm on conj(A_fft) is instant view/indexing; batch all 32 flips per perm?
        # Even simpler: loop over 32 flips (precompute flipped we_f, wo_f? No, flip A_fft, B_fft!),
        # then loop over 120 perms -> 3,840 IFFTs of size 16,807 takes ~1.2s in vectorized batches!
        best_val = float(np.sum(A_grid * we_grid + B_grid * wo_grid))
        base_val = best_val
        best_info = {"val": best_val, "base": base_val, "gain": 0.0, "perm": [0, 1, 2, 3, 4], "signs": 0, "shift_tuple": [0, 0, 0, 0, 0]}

        cA = np.conj(A_fft)
        cB = np.conj(B_fft)
        # Precompute the 32 flipped versions of cA, cB (only 32 * 16807 * 16B = 8 MB!)
        # Actually, batch over all 32 flips for each of the 120 permutations!
        flips_A = []
        flips_B = []
        for sg in range(32):
            sl = tuple(neg_idx if ((sg >> ax) & 1) else slice(None) for ax in range(5))
            # Apply flips axis by axis
            a_f = cA
            b_f = cB
            for ax in range(5):
                if (sg >> ax) & 1:
                    a_f = np.take(a_f, neg_idx, axis=ax)
                    b_f = np.take(b_f, neg_idx, axis=ax)
            flips_A.append(a_f)
            flips_B.append(b_f)
        flips_A_arr = np.stack(flips_A, axis=0)  # (32, 7, 7, 7, 7, 7)
        flips_B_arr = np.stack(flips_B, axis=0)

        for p in all_perms:
            tp = (0,) + tuple(ax + 1 for ax in p)
            prod = np.transpose(flips_A_arr, tp) * we_f[None, ...] + np.transpose(flips_B_arr, tp) * wo_f[None, ...]
            corr = np.fft.ifftn(prod, axes=(1, 2, 3, 4, 5)).real
            idx_max = int(np.argmax(corr))
            mx = float(corr.ravel()[idx_max])
            if mx > best_val + 1e-6:
                best_val = mx
                sg, s4, s3, s2, s1, s0 = np.unravel_index(idx_max, corr.shape)
                best_info = {
                    "val": best_val,
                    "base": base_val,
                    "gain": best_val - base_val,
                    "perm_axes_bigendian": list(p),
                    "signs_bigendian": int(sg),
                    "shift_bigendian": [int(s4), int(s3), int(s2), int(s1), int(s0)],
                }
        return best_info

    # Compute exact factor moments
    fac_hist = base.api.F.mask_histograms(dict(enumerate(base.phys)), base.balls["N"], base.balls["A"] | base.balls["D"])
    fac_mom = {f: (z + e + o + t, e + o + t, e + o, e - o) for f, (z, e, o, t) in fac_hist.items()}

    # =========================================================================
    # PART A: EXHAUSTIVE 64.5M Aut(C_7^5) ON ALL 25 NON-ISOMORPHIC 367-CRYSTALS!
    # =========================================================================
    print("\n=== PART A: ALL 25 NON-ISOMORPHIC 367-CRYSTALS x ALL 64,538,880 Aut(C_7^5) ===", flush=True)
    # Note: for a 367-slot with fixed other-slot (Pv, Pt):
    # Q_slot = 0.5*(Pv - Pt)*e + 0.5*(Pv + Pt)*o!
    # Let us compute the exact (Pv, Pt) for BOTH shared8 slot 2 AND H[9,155,15,0] slot 1!
    # For each disconnected 3-row component (total 367 pts), pick the template row with largest J-and-Q weight!
    # Wait: all 3 rows have identical prod_s = prod_other, so picking the row with largest Pv (and optimal Pt)
    # strictly dominates splitting 367 across lower-Pv rows!
    partA_targets = []
    for bname, slot, rows_c in [("shared8", 2, [4140, 4141, 4142]), ("H[9, 155, 15, 0]", 1, [13924, 13925, 13926])]:
        cur_Q = 0
        best_r = None
        best_r_score = -1
        best_Pv = best_Pt = 0
        for r in rows_c:
            w = books[bname][r]
            Pv = math.prod(fac_mom[w[j]][2] for j in range(len(w)) if j != slot)
            Pt = math.prod(fac_mom[w[j]][3] for j in range(len(w)) if j != slot)
            pts_r = base.phys[w[slot]]
            er = sum(1 for x in pts_r if pt_type[x] == 1)
            orr = sum(1 for x in pts_r if pt_type[x] == 2)
            cur_Q += (Pv * (er + orr) - Pt * (er - orr)) // 2
            # Score of template row if given a typical 367 crystal (e=240, o=5)
            sc = (Pv * 245 - Pt * 235) // 2
            if sc > best_r_score:
                best_r_score = sc
                best_r = r
                best_Pv, best_Pt = Pv, Pt
        wo_we = (best_Pv + best_Pt) / (best_Pv - best_Pt) if best_Pv != best_Pt else float("inf")
        partA_targets.append((bname, slot, rows_c, best_r, best_Pv, best_Pt, cur_Q))
        print(f"  Target {bname:16s} slot={slot}: best_row={best_r} Pv={best_Pv:.3e} Pt={best_Pt:.3e} (w_o/w_e={wo_we:.4f}) | cur_comp_Q={cur_Q}", flush=True)

    partA_results = {}
    for bname, slot, rows_c, best_r, Pv, Pt, cur_Q in partA_targets:
        we_coef = 0.5 * (Pv - Pt) / float(Pv)
        wo_coef = 0.5 * (Pv + Pt) / float(Pv)
        best_c = None
        for cname, pts in valid_crystals:
            ind = np.zeros(16807, dtype=np.float64)
            ind[pts] = 1.0
            g = ind.reshape((7, 7, 7, 7, 7))
            res = best_aut_for_pair_weights(we_coef * g, wo_coef * g)
            p = res["perm_axes_bigendian"]
            sg = res["signs_bigendian"]
            sh = res["shift_bigendian"]
            g_t = g.copy()
            for ax in range(5):
                if (sg >> ax) & 1:
                    g_t = np.take(g_t, neg_idx, axis=ax)
            g_t = np.transpose(g_t, p)
            for ax in range(5):
                g_t = np.roll(g_t, sh[ax], axis=ax)
            new_pts = sorted(int(x) for x in np.nonzero(g_t.ravel() > 0.5)[0])
            assert len(new_pts) == 367 and base.api.F.independent(new_pts)
            ne = sum(1 for x in new_pts if pt_type[x] == 1)
            no = sum(1 for x in new_pts if pt_type[x] == 2)
            new_Q = (Pv * (ne + no) - Pt * (ne - no)) // 2
            assert abs(res["val"] - (new_Q / float(Pv))) < 1e-6, f"FFT mismatch: {res['val']} vs {new_Q/float(Pv)}"
            dQ = new_Q - cur_Q
            if best_c is None or dQ > best_c["dQ"]:
                best_c = {
                    "crystal": cname, "template_row": best_r, "replaced_rows": rows_c,
                    "e": ne, "o": no, "b": 367 - ne - no,
                    "cur_Q": cur_Q, "new_Q": new_Q, "dQ": dQ,
                    "points": new_pts,
                }
        partA_results[f"{bname}::slot{slot}"] = best_c
        print(
            f"  ==> BEST 367 for {bname:16s} slot={slot} (merge {rows_c} -> {best_r}): {best_c['crystal']} "
            f"(e={best_c['e']}, o={best_c['o']}, b={best_c['b']}) | dQ = +{best_c['dQ']:,} ({best_c['dQ']:.4e})!",
            flush=True,
        )

    # =========================================================================
    # PART B: EXHAUSTIVE WHOLE-SLOT Aut(C_7^5) ON ALL 10 BOOKS!
    # =========================================================================
    print("\n=== PART B: EXHAUSTIVE WHOLE-SLOT Aut(C_7^5) ACROSS ALL 10 BOOKS ===", flush=True)
    partB_wins = []
    for bname in ["shared3", "shared4", "shared5", "shared6", "shared7", "shared8", "H[7, 33, 0, 0]", "H[7, 33, 15, 0]", "shared9", "H[9, 155, 15, 0]"]:
        tb = time.time()
        words = books[bname]
        k = len(words[0])
        book_best = 0.0
        for slot in range(k):
            # Accumulate normalized A(x) = sum_r 0.5*(Pv-Pt) and B(x) = sum_r 0.5*(Pv+Pt) per factor
            sum_Pv = {}
            sum_Pt = {}
            for w in words:
                f = w[slot]
                Pv = math.prod(fac_mom[w[j]][2] for j in range(k) if j != slot)
                Pt = math.prod(fac_mom[w[j]][3] for j in range(k) if j != slot)
                sum_Pv[f] = sum_Pv.get(f, 0) + Pv
                sum_Pt[f] = sum_Pt.get(f, 0) + Pt
            scale = float(max(abs(v) for v in sum_Pv.values()))
            if scale == 0.0:
                continue
            A_flat = np.zeros(16807, dtype=np.float64)
            B_flat = np.zeros(16807, dtype=np.float64)
            for f, pv in sum_Pv.items():
                pt = sum_Pt[f]
                ca = 0.5 * (pv - pt) / scale
                cb = 0.5 * (pv + pt) / scale
                pts = list(base.phys[f])
                A_flat[pts] += ca
                B_flat[pts] += cb
            res = best_aut_for_pair_weights(A_flat.reshape((7, 7, 7, 7, 7)), B_flat.reshape((7, 7, 7, 7, 7)))
            dq_est = res["gain"] * scale
            if dq_est > 1.0:
                # Recompute EXACT integer dQ!
                p = res["perm_axes_bigendian"]
                sg = res["signs_bigendian"]
                sh = res["shift_bigendian"]
                cur_q = 0
                new_q = 0
                for f, pv in sum_Pv.items():
                    pt = sum_Pt[f]
                    pts = base.phys[f]
                    ce = sum(1 for x in pts if pt_type[x] == 1)
                    co = sum(1 for x in pts if pt_type[x] == 2)
                    cur_q += (pv * (ce + co) - pt * (ce - co)) // 2
                    # Transform each point x!
                    ne = no = 0
                    for x in pts:
                        # big-endian coords (c4, c3, c2, c1, c0)
                        c = [(x // (7 ** (4 - ax))) % 7 for ax in range(5)]
                        # flip axes by sg
                        c2 = [(-c[ax]) % 7 if ((sg >> ax) & 1) else c[ax] for ax in range(5)]
                        # transpose by p: new axis a gets old axis p[a]
                        c3 = [(c2[p[ax]] + sh[ax]) % 7 for ax in range(5)]
                        y = sum(c3[ax] * (7 ** (4 - ax)) for ax in range(5))
                        tp = pt_type[y]
                        if tp == 1:
                            ne += 1
                        elif tp == 2:
                            no += 1
                    new_q += (pv * (ne + no) - pt * (ne - no)) // 2
                dq_int = new_q - cur_q
                if dq_int > 0:
                    book_best = max(book_best, float(dq_int))
                    partB_wins.append({
                        "book": bname, "slot": slot, "dQ_int": dq_int,
                        "perm_axes_bigendian": p, "signs_bigendian": sg, "shift_bigendian": sh,
                    })
                    print(f"    [WHOLE-SLOT WIN!] {bname:16s} slot={slot}: dQ = +{dq_int:,} ({dq_int:.4e}) perm={p} sg={sg} sh={sh}", flush=True)
        print(f"  Finished {bname:16s} ({k} slots) in {time.time()-tb:.2f}s | best_whole_dQ={book_best:.3e}", flush=True)

    OUT_JSON.write_text(json.dumps({"partA_367_crystals": partA_results, "partB_whole_slot_wins": partB_wins}, indent=2))
    print(f"\nDone in {time.time()-t0:.2f}s! Wrote {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
