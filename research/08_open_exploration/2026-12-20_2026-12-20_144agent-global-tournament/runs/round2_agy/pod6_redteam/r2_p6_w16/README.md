# `r2_p6_w16` — Standalone Pod 4 Double-Method Witness & CE Library Auditor

**Pod:** `pod6_redteam` | **Role:** Pod 4 double-method witness auditor  
**Environment:** Python `3.15.0` (`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`), NumPy `2.5.4`, CPU-only (`CUDA_VISIBLE_DEVICES=""`), stdlib + NumPy only, zero imports from any other pod.  
**Nature:** Independent verification tooling (`is_candidate: false`, `gate_passed: false`). **Zero** all-`d` upper bounds on $\Theta(C_7)$.

---

## Files
- [`script.py`](script.py) — standalone CLI & readiness-suite verifier.
- [`output.json`](output.json) — exact JSON output of the full readiness suite (`PASS: true`, `3.97548 s`, zero warnings under `-W error`).
- [`submission.json`](submission.json) — tournament metadata record.

---

## Sync Usage (Pod 4 Round-2 Re-verification)
```bash
PY="CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error"
# Full readiness suite (7 staged records + 2 base-7 decodes + 25 CE graphs + 10 co-hom + 10 fault tests)
eval $PY script.py --json-out output.json
# Single witness (JSON, whitespace coords, or base-q integer lines)
eval $PY script.py --file <witness.txt> --q 7 --d 8 --expected-size <M> --json-out <out.json>
# Batch directory scan (skips submission/output/gate_result/manifest/ROSTER.json automatically)
eval $PY script.py --dir <pod4_r2_dir> --glob "*.txt" --json-out <sync_pod4_audit.json>
# External CE library witness JSON ({graph, vertices} or list of entries / {n, edges} / {adj})
eval $PY script.py --ce-file <ce_witnesses.json> --json-out <ce_audit.json>
# Built-in Gate v8 CE library & co-homomorphism self-test only
eval $PY script.py --ce-self-test
```

---

## Exactness vs. Numerical Separation
- **Exact arithmetic (`computer-assisted (exact arithmetic)`):**
  - Strict parser + SHA-256 file provenance (rejects duplicates, out-of-range coordinates, malformed rows, size mismatches; supports JSON, whitespace/CSV text, and big-endian base-`q` integer lines).
  - **Method A:** Python big-int coordinate bitmasks over $C_q^{\boxtimes d}$ (and big-int adjacency bitmasks for general graphs).
  - **Method B:** Vectorized NumPy `int16`/`int32` upper-triangular chunked Lee-distance check with per-axis early exit (independent base-`q`/tuple uniqueness check).
  - **Exact maximality:** Separable axis-by-axis dilation ($d$ calls to `np.roll` on the `(q,)*d` bool tensor; exact identity $N[I] = I + \{-1,0,1\}^d$), returning uncovered count and sample free vertices.
  - Exact $\mathbb{F}_p$-rank via modular Gaussian elimination (`pow(a, -1, p)`), exact translation stabilizer with 1D-slice histogram pruning, exact disjoint $2^d$-cube hole count $U = q^d - 2^d M$, exact pure-function-graph axis check, exact integer $S_3 = M(N-M)(N-2M)$.
  - Exact Gate v8 CE library double-method independent-set checks (25 graphs including `K_2`, `Kbar_2..4`, `P_3`, `C_4`, `P_6`, `C_5`, `C_7`, `Cbar_7`, `C_9`, `Cbar_9`, `C_11`, `C_13`, `Pet`, `Petbar`, `C_5^2`, `C_7^2`, `C_9^2`, `C_11^2`, `C_13^2`, `C_7 ⊠ Cbar_7`, `Cbar_7 ⊔ K_1`, `Paley(17)`, `G_27 = SRG(27,10,1,5)`) and 10 exact co-homomorphisms (`P3<=Kbar_2`, `C4<=Kbar_2`, `P6<=Kbar_3`, `P6<=C7`, `Kbar_3<=P6`, `Cbar7<=C5`, `C5<=C7`, `Cbar9<=Cbar7`, `C7<=C9`, `C7<=Pet`).
  - 10/10 adversarial fault-injection tests (wrap-around conflict, Lee-2 boundary accept, duplicate, out-of-range, malformed row, non-maximal witness, base-`q` decode/reject, general graph conflict, bad co-homomorphism, cross-chunk boundary conflict).
- **Numerical (`float64` / `complex128` FFT):**
  - Full $q^d$ `np.fft.fftn` spectral statistics: `parseval_rel_err` (`0.00e+00` to `1.13e-16`), `max|xhat|/M`, `L4`, `E_add` (`round` + integer error check), `E_add/rand`, `S_3` non-DC and $B_{\ge 1}$ phase efficiencies, canonical `b(chi) = #{j : chi_j in {3,4}}` Hamming shells, `beta0`, heavy `b=1` counts and $\mathbb{F}_7$-ranks at `0.50/0.30/0.25`, max shift-inversion overlap.
- **Proved / Killed:** No asymptotic theorem claimed; no prior bucket re-proposed. Caught and fixed one typo in our initial `C5<=C7` test map (`[0,2,4,1,3]` had 4 violations; replaced with verified `[0,1,2,3,4]`, 0 violations).

---

## Verified Staged Readiness Results (`output.json`)

| ID | `d` | `M` | `rate` | Methods A/B | Maximal (free) | `t_A` (s) | `t_B` (s) | `t_max` (s) | `t_fft` (s) | Parseval rel err | `max|xhat|/M` | `L4` | `b=1` share | `beta0` | `rk@0.50` | `stab` | `func` | SHA-256 (12) |
|---|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `staged_d4_108` | 4 | 108 | `3.223710` | PASS (agree) | True (`0`) | 0.0001 | 0.0063 | 0.0002 | 0.0055 | `0.00e+00` | `0.682408` | `3.536330` | `0.637228` | `0.072497` | 4 | 1 | True | `491d27b89b60` |
| `staged_d5_367` | 5 | 367 | `3.257866` | PASS (agree) | True (`0`) | 0.0005 | 0.0007 | 0.0003 | 0.0100 | `0.00e+00` | `0.681036` | `5.149500` | `0.532723` | `0.060585` | 5 | 1 | False | `ce245a1ebca7` |
| `staged_d6_1109` | 6 | 1109 | `3.217278` | PASS (agree) | True (`0`) | 0.0018 | 0.0031 | 0.0008 | 0.0810 | `0.00e+00` | `0.527448` | `1.905422` | `0.386619` | `0.044355` | 0 | 1 | True | `19d5e13f7048` |
| `data_d6_1118` | 6 | 1118 | `3.221615` | PASS (agree) | True (`0`) | 0.0025 | 0.0039 | 0.0009 | 0.0809 | `1.13e-16` | `0.643811` | `3.172360` | `0.372068` | `0.045896` | 4 | 1 | False | `44dc88356a46` |
| `staged_d7_3670` | 7 | 3670 | `3.230264` | PASS (agree) | True (`0`) | 0.0079 | 0.0220 | 0.0050 | 0.2739 | `0.00e+00` | `0.711264` | `12.687088` | `0.196750` | `0.017495` | 7 | 1 | True | `205476ce9aa2` |
| `staged_d7_3686` | 7 | 3686 | `3.232272` | PASS (agree) | True (`0`) | 0.0078 | 0.0194 | 0.0055 | 0.2674 | `0.00e+00` | `0.692482` | `7.349088` | `0.241865` | `0.020461` | 7 | 1 | False | `0ddd04002082` |
| `data_d8_12143` | 8 | 12143 | `3.239968` | PASS (agree) | True (`0`) | 0.0539 | 0.1123 | 0.0347 | 2.3429 | `0.00e+00` | `0.607904` | `9.089041` | `0.155073` | `0.012001` | 8 | 1 | False | `79e5decb5fe8` |

Base-7 decode checks:
- `data_d7_strike3_3670_base7` (`d=7, M=3670`): PASS, maximal (`0` free), `t_A=0.0103s`, `t_B=0.0161s`, `t_max=0.0051s`.
- `data_d8_strike3_12111_base7` (`d=8, M=12111`): PASS, maximal (`0` free), `t_A=0.0650s`, `t_B=0.1670s`, `t_max=0.0484s`.

Pairwise overlaps:
- `d6_1109_vs_1118`: intersection `14`, union `2213`.
- `d7_3670_vs_3686`: intersection `10`, union `7346`.
- `d7_3670_text_vs_base7`: intersection `10`, union `7330` (distinct `M=3670` witnesses).

All 25/25 CE library independent sets, 4/4 `C_q^2` cross-checks (`C_5^2=5, C_7^2=10, C_9^2=18, C_13^2=39`), 10/10 co-homomorphisms, and 10/10 adversarial fault-injection tests PASSED.
