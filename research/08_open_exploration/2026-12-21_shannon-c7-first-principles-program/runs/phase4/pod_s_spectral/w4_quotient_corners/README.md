# Phase 4 / W4 — asymmetric, weighted-type and quotient corner mechanisms on Q

**Worker:** `c7-pod-s/c7-s-w4` (task-68, tree-6be26c8968d658d3)
**Date:** 2026-12-21
**Read-only inputs:** `PHASE3_SYNTHESIS.md`, `PHASE2_SYNTHESIS.md` Q_H section, prior phase dirs.
**Write scope:** `runs/phase4/pod_s_spectral/w4_quotient_corners/` only.

## 0. Bottom line

Target `Q=Q_H=Q_{<(1,2,3)>}` (49 vertices, 637 edges, 26-regular, α(Q)=4, ω(Q)=8,
θ(Q)=θ(C7)³/7=5.216754752740535) was reconstructed and calibrated independently here.
No asymmetric/weighted-type/quotient corner mechanism producing a C1–C4 admissible
corner or a valid monotone multiplicative functional below θ(Q) was found.

1. **Kbar2 forcing and Q/Qbar asymmetry.** `C1+C3` force
   `C(Kbar_m)=simplex`. Wrong-side operations pass at `Q` (α=4) but fail at `Qbar`
   (α=8) with exact values:
   - `TH(G)` wrong side: `f(Q)=θ(Qbar)=9.3928126≥4`, `f(Qbar)=θ(Q)=5.2167548<8`;
   - `VP(G)` wrong side: `f(Q)=49/4=12.25`, `f(Qbar)=49/8=6.125<8`;
   - antiblocker `C_theta(G)*`: same values as `TH(G)` wrong side, `f(Qbar)=5.21675<8`.
   Kbar2 already kills all of them; `Qbar` gives additional exact α-witnesses.
2. **Asymmetric enlargement `C_λ(G)=conv(TH(Gbar)∪λVP(G))`.**
   For vertex-transitive `G`, `f_λ(G)=1/max(1/θ(G), λ α(G)/n)`.
   - On `Q`: threshold `λ_Q = 49/(4θ(Q)) = 2.3482 > 1`; hence `f_λ(Q)=θ(Q)` for
     every `λ≤1` (the set may enlarge: at `λ=1` an independent-set indicator of Q
     lies outside TH(Qbar)). No value drop below θ(Q) in the allowed range.
   - On `Qbar`: threshold `λ0 = θ(Q)/8 = 0.6520943`; for `λ>λ0`,
     `f_λ(Qbar)=49/(8λ)<θ(Qbar)=9.3928126`. Kbar2 forces `λ≤0.5`.
   - Product constraint: `f_λ(Q)f_λ(Qbar)≥49=α(Q⊠Qbar)` (the diagonal is an
     independent set of size 49 in `Q⊠Qbar`) holds iff `λ≤θ(Q)/8=λ0`.
   - Thus every Kbar2-admissible `λ≤1/2` leaves both Q and Qbar values unchanged,
     and every `λ>λ0` that lowers Qbar violates the product constraint. Exact
     conflict: `λ0=0.6520943 > 0.5`.
3. **Tensor-root sets `D_k^A`, `D_k^B`** (from Phase 2): for vertex-transitive `G`,
   sup geo is `1/θ(G)`; if convex, value is exactly θ(G). On Q gives 5.2167548, on
   Qbar 9.3928126; never below θ. Axiom/status as Phase 2 (C1/down-closed proved,
   C2-left or C4 partially, convexity/C2-right/C3 open).
4. **Quotient/coset mechanism (b) is negative for an upper bound.**
   Verified `π:C7³→Q` is a 7-fold covering graph map (H=<(1,2,3)>, H∩D3={0}; closed
   neighborhood maps bijectively; `π(D3)=S_H`), and the preimage of a 4-set
   independent set of Q is an independent 28-set in C7³. In general
   `α^H(C7^{3n})=7^n α(Q^n)` and hence `Theta(C7)^3 ≥ 7 Theta(Q)`, i.e.
   `Theta(Q) ≤ Theta(C7)^3/7`. This is a **lower-bound relation for C7 / upper
   bound for Q**, the wrong direction to upper-bound Q below θ(Q). The θ value is
   exactly `θ(C7)³/7=θ(Q)`. Known points check: `θ` and fractional clique cover
   satisfy `f(Q)=f(C7)³/7` exactly; fractional Haemers `H_f(Q)≤49/8=H_f(C7)³/7`.
   No all-graph monotone multiplicative functional was built from H-invariant
   codes: the H-invariant code rate is exactly `Theta(Q)` (unknown).
5. **Weighted-type corners (c).** No P-dependent enlargement satisfying P1–P4 was
   constructed. At uniform type the Kbar2 forcing and the `C_λ` thresholds apply;
   the weighted-type coordinate is being handled by w2. Prior phase-0 results:
   weighted theta equals alpha on all tested exact types and Schrijver θ′=θ.

## 1. Q calibration (independently reproduced)

| quantity | value | method/check |
|---|---:|---|
| vertices / edges / degree | 49 / 637 / 26 | direct construction from `S_H=π({-1,0,1}³\{0})` |
| complement `Qbar` | 49 vertices, 539 edges, degree 22 | 49·22/2=539 |
| vertex-transitive | true under Z7² translations | all 49² translation conjugations checked |
| α(Q) | 4 | HiGHS MILP, witness verified independent |
| ω(Q)=α(Qbar) | 8 | HiGHS MILP on complement |
| θ(Q) CLARABEL / SCS | 5.216754757 / 5.216754753 | SDP; exact `θ(C7)³/7=5.216754752740535` |
| θ(Qbar) CLARABEL / SCS | 9.392812656 / 9.392812642 | SDP; exact `49/θ(Q)=9.392812643580507` |
| θ(Q)θ(Qbar) | 49 | exact product |
| θ(Q²) | 27.214530150240957 | recorded prior; `=θ(Q)²` |
| fractional clique cover Q | 49/8=6.125 | `n/ω(Q)` exact |
| α(Q²) | in [21,23] | recorded Phase 3 |
| C7³ covering | 7-fold, deck H | `H∩D3={0}`, `π(D3)=S_H`, neighborhood bijection |

The proof certificates and solver outputs are in
[01_q_calibration.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w4_quotient_corners/outputs/01_q_calibration.json>).

## 2. Exact asymmetric-corner/operation table on Q and Qbar

For vertex-transitive G, `max geo C_theta(G)=1/θ(G)` and `max geo VP(G)=α(G)/n`
(θ(G)θ(Gbar)=n). Hence:

| operation | value at Q (n=49, α=4, θ=5.21675) | value at Qbar (n=49, α=8, θ=9.39281) | status |
|---|---:|---:|---|
| `C_theta` (baseline) | 5.2167548 | 9.3928126 | theta corner |
| `C_λ`, λ≤1/2 (Kbar2-admissible) | 5.2167548 | 9.3928126 | unchanged; no separation |
| `C_λ`, λ=θ(Q)/8=0.652094 | 5.2167548 | 9.3928126 | product=49 exactly; Kbar2 already fails |
| `C_λ`, λ=1 | 5.2167548 | 6.125 | overshoots Qbar below α=8; product <49; Kbar2 fails |
| `TH(G)` wrong side | 9.3928126 (valid ≥4) | 5.2167548 (<8 invalid) | fails at Qbar and Kbar2 |
| `VP(G)` wrong side | 12.25 (valid) | 6.125 (<8 invalid) | fails at Qbar and Kbar2 |
| antiblocker `C_theta*` | 9.3928126 (valid) | 5.2167548 (<8 invalid) | fails at Qbar and Kbar2 |
| tensor roots `D_k` | 5.2167548 | 9.3928126 | no drop; axioms open |

**Exact product check.** `Q⊠Qbar` contains the diagonal `{(v,v)}` of size 49
(directly verified independent), so every spectral point must satisfy
`f(Q)f(Qbar)≥49`. Whenever `C_λ` lowers `Qbar` (`λ>θ(Q)/8`), it violates this
bound (`θ(Q)·49/(8λ)<49`); for `λ≤θ(Q)/8` it does not lower Qbar and `Q` is never
lowered for `λ≤1` because `α(Q)/n=4/49=0.08163<1/θ(Q)=0.19169`.

**Kbar2 forcing (from Phase 2, re-used).** C1+C3 force
`C(Kbar_m)=simplex`; for `λ>1/2`, `(λ,λ)∈C_λ(Kbar2)` has sum `2λ>1` and
`f_λ(Kbar2)=1/λ<2`. Wrong-side `VP`, `TH`, antiblocker all give `f(Kbar2)=1<2`.

## 3. Quotient / H-invariant mechanism

Let `H=< (1,2,3)>⊂Z7³`, `|H|=7`, and `π(x)=(x2−2x1, x3−3x1) mod7`. Verified:

- `H∩{−1,0,1}³ = {0}`, so `π` is injective on `D3={−1,0,1}³\{0}` and on
  `D3∪{0}`; `π(D3)=S_H` (26 elements). Hence `π:C7³→Q` maps edges to edges and
  closed neighborhoods bijectively (a 7-fold covering map).
- For an independent set `S⊂V(Q^n)`, `π^{-n}(S)` is H^n-invariant and independent
  in `C7^{3n}` of size `7^n|S|`. Conversely every H^n-invariant independent set of
  `C7^{3n}` is a preimage. Therefore
  `α^H(C7^{3n}) = 7^n α(Q^n)` and
  `Theta(C7)^3 ≥ 7 Theta(Q)`, i.e. `Theta(Q) ≤ Theta(C7)^3/7`.
- Explicit check: a 4-set independent set of Q lifts to a 28-set independent set
  of C7³ with 0 conflicts; recorded `α(C7³)=33`.
- `θ(C7)^3/7 = θ(Q)` exactly. Known spectral points: `θ` and fractional clique
  cover satisfy `f(Q)=f(C7)^3/7` (both equalities); fractional Haemers prior
  bounds satisfy `H_f(Q)≤49/8=H_f(C7)^3/7`.

**Why this is not an upper bound on Q below θ(Q).** The covering relation bounds
`Theta(Q)` from above by `Theta(C7)^3/7`; a small `Θ(C7)` would imply small
`Θ(Q)`, but a small `Θ(Q)` does not give a small upper bound on `Θ(C7)` (the
conditional equality is `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)`, with converse not proved). The
H-invariant code rate is precisely `Θ(Q)`, so it is tautological/unknown. Weighted
theta on the cover is exactly `θ(Q)`. No new all-graph monotone multiplicative
functional was obtained.

## 4. Weighted-type corners

No P-dependent enlargement satisfying P1–P4 was found. The uniform type is the
maximizer for vertex-transitive Q; at uniform type the Kbar2 forcing and the
`C_λ`/product threshold apply. Prior phase-0 data: weighted theta equals alpha on
all exact tested types; Schrijver θ′=θ on Q/Q² and tested types. Weighted-type
corner analysis is coordinated with w2; no candidate is claimed here.

## 5. Calibration gates / conclusion

- **C5:** `θ(C5)=√5`; `C_λ(C5)=√5` for all λ≤1; Kbar2 forces λ≤1/2; unchanged
  from Phase 2. No new C5-tight corner obtained.
- **G27:** `θ(G27)=9`; `C_λ` window `[9/14,3/4]` passes G27≤7 but violates Kbar2
  and product; tensor roots give 9>7; no new candidate.
- **C7 ladder:** α `3,10,33`; θ `3.3176672, 11.0069157, 36.5172833`. No
  Kbar2-admissible corner operation changes these values; Q target
  `θ(Q)=5.216754752740535` remains open, `Theta(Q)∈[√21,5.21675475]`.
- **Verdict:** all asymmetric/wrong-side/antiblocker/λ-enlargement and quotient
  attempts reduce to exact failures; no C1–C4 corner or monotone multiplicative
  functional below θ(Q) was produced.

## 6. Files and reproduction

Scripts:
[01_q_calibration.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w4_quotient_corners/scripts/01_q_calibration.py>),
[02_q_corners.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w4_quotient_corners/scripts/02_q_corners.py>),
[03_quotient_mechanism.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w4_quotient_corners/scripts/03_quotient_mechanism.py>),
[04_q_corner_ledger.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w4_quotient_corners/scripts/04_q_corner_ledger.py>).

Outputs:
[01_q_calibration.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w4_quotient_corners/outputs/01_q_calibration.json>),
[02_q_corners.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w4_quotient_corners/outputs/02_q_corners.json>),
[03_quotient_mechanism.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w4_quotient_corners/outputs/03_quotient_mechanism.json>),
[q_corner_ledger.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w4_quotient_corners/outputs/q_corner_ledger.json>).

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_q_calibration.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_q_corners.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_quotient_mechanism.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_q_corner_ledger.py
```

All prior campaign paths and protected directories were read-only; no git, no package
installs, no compiled artifacts, no `__pycache__`.
