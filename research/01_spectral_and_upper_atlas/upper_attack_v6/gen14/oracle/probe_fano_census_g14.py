#!/usr/bin/env python3
r"""
Generation 14 Phase B — Fano-Galois 3-Body Bispectrum Census (#207) (@oracle-coder)
Computes for S_1..S_5, S_{5,lin}, AND EXACT S_{10}(134,753):
  1. Exact Fano-triple count N_Fano(S) = #{(x,y,z) in S^3 : x + 2y + 4z = 0 mod 7}
     (verified BOTH directly in spatial coordinates AND via 7^{-n} sum_w z_w z_{2w} z_{4w}!),
     split into trivial (x=y=z, count=|S|) vs non-trivial (x,y,z distinct, weight >= 2),
     plus exact weight histogram of non-trivial Fano triples!
  2. Exact bispectrum decomposition of 7^{-n} sum_w Re(z_w z_{2w} z_{4w}) and unsigned
     7^{-n} sum_w |z_w z_{2w} z_{4w}| across:
       - Mode-wise: DC, A_n \ {0}, Z_n, Bragg (n3=1, n2=0), Pure3 ({0,+-3}^n \ {0});
       - x2-Orbit-invariant classes: DC, 2-in-A_n (1-in-Z_n), 1-in-A_n (2-in-Z_n), 0-in-A_n (3-in-Z_n).
  3. Weighted Lovasz-active Fano bispectrum 7^{-n} sum_w W_Lov(w) z_w z_{2w} z_{4w} &
     continuous-torus box-weighted Fano bispectrum 7^{-n} sum_w c(w)c(2w)c(4w) z_w z_{2w} z_{4w}!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle/probe_fano_census_g14.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_EDGE_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
ALPHA_FULL = np.array([(1.0 + 2.0 * C_EDGE_7 * math.cos(2.0 * math.pi * k / 7.0)) / (1.0 + 2.0 * C_EDGE_7) for k in range(7)])
C_FULL = np.array([math.cos(math.pi * min(k, 7 - k) / 7.0) ** 2 for k in range(7)])
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle")


def analyze_witness_fano(name: str, pts: np.ndarray, lh) -> dict:
    M, d = pts.shape
    N = 7 ** d
    f_hat = lh.fft_indicator_zn(pts, 7).ravel()
    grid = np.indices((7,) * d).reshape(d, -1).T
    pow7 = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    idx2 = ((2 * grid) % 7) @ pow7
    idx4 = ((4 * grid) % 7) @ pow7

    B = f_hat * f_hat[idx2] * f_hat[idx4]  # exact Fano-Galois bispectrum in Z[(1+sqrt(-7))/2]!
    tot_fft = float(np.real(np.sum(B)) / N)
    imag_err = float(abs(np.imag(np.sum(B))) / N)
    assert imag_err < 1e-8
    N_fano = int(round(tot_fft))
    assert abs(tot_fft - N_fano) < 1e-6

    # Direct spatial exact count & non-trivial weight histogram (for M <= 400):
    pt_set = {tuple(int(v) for v in row) for row in pts}
    wt_hist = Counter()
    spatial_cnt = 0
    for x in pts:
        for y in pts:
            # x + 2y + 4z = 0 mod 7  <=>  4z = -(x + 2y)  <=>  z = -2(x + 2y) = (5x + 3y) mod 7!
            z = tuple(int((5 * x[j] + 3 * y[j]) % 7) for j in range(d))
            if z in pt_set:
                spatial_cnt += 1
                wt = sum(1 for j in range(d) if int(x[j]) != int(y[j]))
                wt_hist[wt] += 1
    assert spatial_cnt == N_fano, f"Spatial {spatial_cnt} != FFT {N_fano}!"
    assert wt_hist[0] == M and wt_hist[1] == 0  # ZERO weight-1 solutions on C_7^d!

    # Mode classifications:
    n1 = np.sum((grid == 1) | (grid == 6), axis=1)
    n2 = np.sum((grid == 2) | (grid == 5), axis=1)
    n3 = np.sum((grid == 3) | (grid == 4), axis=1)
    is_dc = (n1 + n2 + n3) == 0
    is_act = (~is_dc) & (n3 == 0)
    is_ker = n3 > 0
    is_bragg = (n3 == 1) & (n2 == 0)
    is_pure3 = (n1 == 0) & (n2 == 0) & (n3 > 0)

    # x2-orbit-invariant class by # of distinct nonzero abs-values present in w:
    n_distinct_nz = (n1 > 0).astype(int) + (n2 > 0).astype(int) + (n3 > 0).astype(int)
    orb_2inA = (~is_dc) & (n_distinct_nz == 1)  # 2 of {w,2w,4w} in A_n, 1 in Z_n
    orb_1inA = (~is_dc) & (n_distinct_nz == 2)  # 1 of {w,2w,4w} in A_n, 2 in Z_n
    orb_0inA = (~is_dc) & (n_distinct_nz == 3)  # ALL 3 of {w,2w,4w} in Z_n!

    def blk(mask: np.ndarray) -> dict:
        s_re = float(np.real(np.sum(B[mask])) / N)
        s_abs = float(np.sum(np.abs(B[mask])) / N)
        return {"signed": s_re, "unsigned": s_abs, "ratio": (s_re / s_abs if s_abs > 1e-15 else 0.0), "count": int(np.sum(mask))}

    # Weighted Fano bispectra:
    # (1) Lovasz active weight W_Lov(w) = prod alpha(w_j) (zero on Z_n!)
    w_lov = np.prod(ALPHA_FULL[grid], axis=1)
    lov_dc = float(np.real(B[0]) / N)
    lov_act = float(np.real(np.sum(w_lov[is_act] * B[is_act])) / N)
    # (2) Continuous-torus cube weight (2^d)^3 c(w) c(2w) c(4w) -> spatial 3-body box kernel!
    c_d = np.prod(C_FULL[grid], axis=1) * (2 ** d)
    c_tri = c_d * c_d[idx2] * c_d[idx4]
    cont_tot = float(np.real(np.sum(c_tri * B)) / N)
    cont_dc = float(c_tri[0] * np.real(B[0]) / N)
    cont_act = float(np.real(np.sum(c_tri[is_act] * B[is_act])) / N)
    cont_ker = float(np.real(np.sum(c_tri[is_ker] * B[is_ker])) / N)

    d_dc = blk(is_dc); d_act = blk(is_act); d_ker = blk(is_ker)
    d_o2 = blk(orb_2inA); d_o1 = blk(orb_1inA); d_o0 = blk(orb_0inA)
    nontriv = N_fano - M
    fano_ratio = N_fano / float(M)
    print(f"  {name:6s} (d={d}, M={M:3d}): N_Fano={N_fano:7d} (triv={M:3d}, nontriv={nontriv:7d}, N_Fano/M={fano_ratio:8.4f}, exp={math.log(max(N_fano,1),7)/d:.4f})")
    print(f"    Mode split [signed / unsigned]: DC={d_dc['signed']:8.2f} | A_n={d_act['signed']:+9.2f}/{d_act['unsigned']:9.2f} | Z_n={d_ker['signed']:+9.2f}/{d_ker['unsigned']:9.2f}")
    print(f"    Orb  split [signed / unsigned]: 2inA={d_o2['signed']:+8.2f}/{d_o2['unsigned']:8.2f} | 1inA={d_o1['signed']:+9.2f}/{d_o1['unsigned']:9.2f} | 0inA(3inZ)={d_o0['signed']:+9.2f}/{d_o0['unsigned']:9.2f}")
    print(f"    Weighted: Lov_act={lov_act:+.4f} (vs DC={lov_dc:.2f}) | Cont3: tot={cont_tot:.2f} (DC={cont_dc:.2f}, A_n={cont_act:+.2f}, Z_n={cont_ker:+.2f}) | wts={dict(sorted(wt_hist.items()))}")

    return {
        "d": d, "M": M, "N_Fano": N_fano, "nontriv": nontriv, "N_Fano_over_M": fano_ratio,
        "M3_over_7d": (M ** 3) / float(N),
        "wt_hist": {str(k): int(v) for k, v in sorted(wt_hist.items())},
        "modes": {"DC": d_dc, "A_n": d_act, "Z_n": d_ker, "Bragg": blk(is_bragg), "Pure3": blk(is_pure3)},
        "orbits": {"2inA": d_o2, "1inA": d_o1, "0inA": d_o0},
        "weighted": {
            "Lov_DC": lov_dc, "Lov_act": lov_act, "Lov_tot": lov_dc + lov_act,
            "Cont3_tot": cont_tot, "Cont3_DC": cont_dc, "Cont3_act": cont_act, "Cont3_ker": cont_ker,
        },
    }


def analyze_s10_fano(s10, lh) -> dict:
    """EXACT 10D Fano-triple count N_Fano(S_10) & mode split via O(19^4) 5D-FFT tensor contraction!"""
    M10 = s10.size
    assert M10 == 134753
    fL = np.stack([lh.fft_indicator_zn(s10.sg5_19[i], 7).ravel() for i in range(19)], axis=0)  # (19, 16807)
    fR = np.stack([lh.fft_indicator_zn(s10.g5_19[i], 7).ravel() for i in range(19)], axis=0)   # (19, 16807)
    grid5 = np.indices((7,) * 5).reshape(5, -1).T
    pow7_5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    idx2_5 = ((2 * grid5) % 7) @ pow7_5
    idx4_5 = ((4 * grid5) % 7) @ pow7_5
    n3_5 = np.sum((grid5 == 3) | (grid5 == 4), axis=1)
    act5 = (n3_5 == 0).astype(np.float64)
    M_pair = np.zeros((19, 19), dtype=np.float64)
    for p, q in s10.active_pairs:
        M_pair[int(p), int(q)] = 1.0

    def contract_5d_fano(wL: np.ndarray, wR: np.ndarray) -> float:
        # TL[a,b,c] = (1/7^5) sum_w wL[w] fL[a,w] fL[b,2w] fL[c,4w]
        TL = np.einsum("w,aw,bw,cw->abc", wL, fL, fL[:, idx2_5], fL[:, idx4_5], optimize=True) / (7 ** 5)
        TR = np.einsum("w,aw,bw,cw->abc", wR, fR, fR[:, idx2_5], fR[:, idx4_5], optimize=True) / (7 ** 5)
        U = np.einsum("abc,ai,bj,ck->ijk", TL, M_pair, M_pair, M_pair, optimize=True)
        return float(np.real(np.sum(U * TR)))

    ones5 = np.ones(16807, dtype=np.float64)
    tot_fano = contract_5d_fano(ones5, ones5)
    N_fano_10 = int(round(tot_fano))
    assert abs(tot_fano - N_fano_10) / max(1.0, tot_fano) < 1e-9
    dc10 = (float(M10) ** 3) / float(7 ** 10)
    act_plus_dc = contract_5d_fano(act5, act5)
    act_10 = act_plus_dc - dc10
    ker_10 = tot_fano - act_plus_dc
    # Also Lovasz-weighted Fano bispectrum on S_10:
    w_lov5 = np.prod(ALPHA_FULL[grid5], axis=1)
    lov_tot_10 = contract_5d_fano(w_lov5, w_lov5)
    lov_act_10 = lov_tot_10 - dc10
    print(f"  S10    (d=10, M={M10}): N_Fano={N_fano_10:12d} (triv={M10}, nontriv={N_fano_10-M10:12d}, N_Fano/M={N_fano_10/M10:10.4f}, DC=M^3/7^10={dc10:10.2f})")
    print(f"    Mode split [signed]: DC={dc10:10.2f} | A_10={act_10:+12.2f} | Z_10={ker_10:+12.2f} | Lov_act={lov_act_10:+12.2f} (Lov_tot={lov_tot_10:.2f})")
    return {
        "d": 10, "M": M10, "N_Fano": N_fano_10, "nontriv": N_fano_10 - M10,
        "N_Fano_over_M": N_fano_10 / float(M10), "DC": dc10,
        "A_10_signed": act_10, "Z_10_signed": ker_10,
        "Lov_act": lov_act_10, "Lov_tot": lov_tot_10,
    }


def main():
    t0 = time.perf_counter()
    print("=" * 92)
    print("GEN 14 FANO-GALOIS 3-BODY BISPECTRUM CENSUS (#207): x + 2y + 4z = 0 (mod 7)")
    print("=" * 92)
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    out = {}
    for nm in ["S1", "S2", "S3", "S4", "S5_lin", "S5"]:
        out[nm] = analyze_witness_fano(nm, np.asarray(wits[nm], dtype=np.int64), lh)
    out["S10"] = analyze_s10_fano(wits["S10_blocks"], lh)
    out_path = OUT_DIR / "probe_fano_census_g14_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Fano-Galois census to {out_path} in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
