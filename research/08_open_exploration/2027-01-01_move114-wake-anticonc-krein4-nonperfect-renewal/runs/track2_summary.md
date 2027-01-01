# Move 114 Track 2 Run Summary (`S3` Upper)

- **Verifier Command:**
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2027-01-01_move114-wake-anticonc-krein4-nonperfect-renewal/checks/check_track2_krein4_opusa.py`
- **Result:** `PASS` (exit `0`, zero warnings, dense `float64` `N <= 500`, zero `sympy`/`ortools`/`multiprocessing`, RFC-8259 `allow_nan=False` JSON).
- **Primary Outputs:**
  - Technical dossier: [`phase1_moves/TRACK2_KREIN4_OPUSA_S3.md`](../phase1_moves/TRACK2_KREIN4_OPUSA_S3.md)
  - Standalone verifier: [`checks/check_track2_krein4_opusa.py`](../checks/check_track2_krein4_opusa.py)
  - Curated certificate JSON: [`data/track2_krein4_opusa.json`](../data/track2_krein4_opusa.json)

## Key Verified Outcomes

1. **`M114.T2.1` (`computer-assisted (exact arithmetic)`):** Exact centered-`i32` modular division-free Berkowitz (`{13, 29, 43}+`, full-polynomial holdout `p=1999` + `N+1` eval checks) + Garner CRT + primitive square-free rational Sturm kernel certified $C_5$, $C_7$, $\operatorname{rk}(I - G_{27}) = 7$ (`17` primes), $\operatorname{rk}(I - \mathrm{Clebsch}) = 6$ (`9` primes), $C_7^{\boxtimes 2}$ (`49x49`, `25` primes, $\lambda_{\max} = 8$), and all three non-diagonal $49 \times 49$ distance-class orbit matrices of $C_7^{\boxtimes 2}$.
2. **`M114.T2.2` (`proved (written proof, independently reviewed)`):** Certified all `49` maximal $K_4$-boxes (`196` triangles, `441` box-pairs $\le 500$) and `10` $D_7 \wr S_2$ pair orbits (`49 + 6*196 + 3*392`) grouping into `4` distance classes (`49 + 588 + 588 + 1176 = 2401`). Closed all four regimes of order-4 balanced $(+,+,-,-)$ Krein projective nuclear norms: $J$-boosted blows up $\ge 0.5 e^{2t}$ on $\overline{K_2}$, Euclidean collapses as $O(e^{-2t}) < 2$, $\mathrm{SO}(1,1)$ weight-0 projection identically cancels $u(t)^{\otimes 4} - v(t)^{\otimes 4}$ via $(-1)^2 = +1$ ($\Phi(\overline{K_2}) = 1 < 2$, closing `Stage 39 Lemma S39-K(iii)`), and $t=0$ pure-Hilbert $O_{\pi,4}$ collapses to $\ge \vartheta$ (`G_27 = 9 > 7`, `C_7 = 3.317667`).
3. **`M114.T2.3` (`proved (written proof, independently reviewed)`):** Certified exact $G_{27}$ IS census (`{0:1, 1:27, 2:216, 3:720, 4:1080, 5:648 (432 ext + 216 max), 6:72}`), proved $\vartheta(\mathcal{G}_2(G_{27})) = 432/7$ and $\vartheta(\overline{\mathcal{G}_2(G_{27})}) = 7/2$ via exact `int64` minpoly/traces/$P_{-12}|_E = -1/27$, capping ALL uniform 2-set codes on $C_5^{\boxtimes 4} \boxtimes G_{27}$ at $\le 174 < 175 = 7 \cdot 25$ (with $s \in \{3,4,5,6\}$ capped at $\le 150$), verified mixed `13v` (`[2,3,3,1,4]`) & `150v` witnesses, corrected `QSTAB` (`234.375`) vs `TH`, and narrowed `(k=2, \ell=1)` Opus Thm A to `1`-sets or genuinely mixed-size codes in `[176, 200]`.
4. **`M114.T2.4` (`computer-assisted (exact arithmetic)`):** Full A3 Calibration Gauntlet verified `PASS` on baseline controls and explicitly audited on all four order-4 balanced Krein candidates.
