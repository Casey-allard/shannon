# Move 109 — Track 3 (`S4`) Execution Summary

**Status:** Complete (`check_track3_gluing_seeds.py` PASS under `python3 -B -W error`, `wick` scratch clean).
**Corridor Impact:** Corridor unchanged ($3.258858884021 < \Theta(C_7) \le 3.3176672074$).

## Key Outcomes

1. **Target (3a) — Exact $\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \in \{51, 52\}$ (`>= 54` Unconditionally Ruled Out):**
   - Exact $\alpha(C_7 \boxtimes C_5^{\boxtimes 2}) = 15$ (`OPTIMAL`) certified independently by OR-Tools CP-SAT (`0.19s`) and pure-Python exact $(\max,+)$ transfer DP over all $1,411$ independent sets of $C_5^{\boxtimes 2}$ ($17$ canonical $\mathrm{Aut}(C_5^{\boxtimes 2})$ orbits).
   - By $K_2$-slice double counting ($\alpha(K_2 \boxtimes G) = \alpha(G)$), $2\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \le 7 \cdot 15 = 105 \implies \alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \le 52 < 54$ (`[proved]` + `[computer-assisted]`). Any $|S|=52$ witness must have exact row/column sums $(7,8,7,8,7,8,7)$.

2. **Target (3b) — New Verified Gluing Records (`[computer-assisted (exact arithmetic)]`):**
   - **$C_7^{\boxtimes 3} \boxtimes C_5$:** Raised from `70`/`71` to **`73`** (rate `3.196043`), gluing explicitly to **`1,066`** zero-conflict vertices in $C_7^{\boxtimes 6}$ (vs. `980`).
   - **$C_7^{\boxtimes 4} \boxtimes C_5$:** Raised from `230` to **`234`** (rate `3.198400`, with `235` also observed on `wick` prior to process halt), gluing explicitly to **`10,981`** zero-conflict vertices in $C_7^{\boxtimes 8}$.
   - **$C_7^{\boxtimes 3} \boxtimes C_5^{\boxtimes 2}$:** Confirmed at **`166`** (rate `3.214001`, gluing to `5,517` in $C_7^{\boxtimes 6} \boxtimes C_5^{\boxtimes 2}$).

3. **Target (3c) — Two-Round `agy` Cross-Family Synthesis on Low-Conflict-Degree Seeds:**
   - **Equivalence (`[proved]`):** $\bar{d}(S_k) = e^{o(k)}$ at rate $R \iff \Theta(C_7) \ge R$.
   - **Refutation (`[proved]` / `[refuted]`):** The $(3R/7)^k$ wall applies only to pseudorandom/zero-spectrum seeds; Time-sharing (`T5`) achieves $\bar{d}_{\mathrm{cl}} \le 1.00050321^k$ at $R = 3.26$ (and $1.02603302^k$ at $\vartheta_7$, correcting Round 1's linearization slip).
   - **Converses (`[proved]`):** Exact Sinkhorn–Motzkin–Straus floor $c_{\mathrm{type}}(R) = \log(R/3)$ on $[3, 3\cdot 2^{1/3}]$; block-$b$ lower bound $\log R - \frac{1}{b}\log\alpha(C_7^{\boxtimes b})$; Homomorphism Rigidity proving $\bar{d}(B)=0 \implies R = 3$ strictly for full-rank Regime-1 Bohr sets; Covering-Pivot Conservation proving $\bar{d}_{\mathrm{cl}}(B) \ge 3^{k-m}$ ($1.11379^k$ at $3.26$, exponent $0.107767$) for all covering pivots and $m=1$, exhaustively verified at $(m,k)=(2,3)$ (`114,912` full-rank) and $(2,4)$ (`2,930,256 = 1,224 × 2,394` lossless row-0 canonicalized representatives covering all `5,745,600` full-rank of `7^8 = 5,764,801` total matrices); and two hard barriers isolating the remaining Cube–Cover Conjecture.

## Verification

- `check_track3_gluing_seeds.py`: **PASS** (`-B -W error`, `calibration_suite.run_selftest()` PASS, `0` conflicts on all 6 raw witnesses and all 5 glued lifts, exact `Fraction` checks on Bohr/Cube–Cover identities, `< 2s`).
