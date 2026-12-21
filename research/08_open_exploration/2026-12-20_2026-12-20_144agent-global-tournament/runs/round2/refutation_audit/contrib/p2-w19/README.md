# p2-w19 — refutation audit: exact LP/support reproduction of W04 and MS-QUAD co-hom violations

**Agent:** `p2-w19` · **Pod:** `pod2_vrana` · **Workstream:** `refutation_audit` (Round 2 redirect; PO-1/PO-2 searches stopped)
**Tree/task labels:** tree `c5f2cc0dd3e255de`; logical tasks `r2-po1`, `r2-po2`, `reallocate`.
**Status:** `computer-assisted (exact arithmetic)` for the algebraic/rational certificates; the HiGHS LP evaluations are `numerical` cross-checks. **No Round-1 artifact was modified.** All files are in this directory only.

## Claim

Independent reproduction (no imports from other agents' evaluators) of the gate-v7 co-homomorphism refutations:

1. **W04 (`P2-W04-CLOSEDWALK-FCC`)** with `c_j(v)=((I+A)^j)_{vv}`, `w_v=c4(v)^3*c5(v)^{-2.23}`, `C(G)=D_w QSTAB(G)^o ∩ STAB(G)^o`, `phi(G)=1/max_{b∈C(G)} min_v b_v`:
   - `phi(P3) = 2.436977360451807254...` (given decimal `2.4369773605` is the 10-dp rounding) **> 2 = phi(Kbar_2)** — violates co-hom `P3 <= Kbar_2` by `0.4369773604518072`.
   - `phi(C4) = 2.068510089292281096...` (given `2.0685100893`) **> 2 = phi(Kbar_2)** — violates `C4 <= Kbar_2` by `0.0685100892922810`.
   - `phi(P6) = 3.373720863910995344...` (given `3.3737208639`) **> 3 = phi(Kbar_3)** — violates `P6 <= Kbar_3` by `0.3737208639109953`.
   - Also `phi(C7) = 3.278602262107158316...` and `phi(P6) - phi(C7) = 0.0951186018038370 > 0` — violates `P6 <= C7`.
2. **MS-QUAD (`P2-W22-MS-QUAD-47`)** `q(G)=min_{x∈Δ} x^T(I+(4/7)A_G)x`, `phi=1/q`:
   - `q(P6) = 61/201` exactly, `phi(P6)=201/61 = 3.295081967213...`.
   - `q(Kbar_3) = 1/3` exactly, `phi(Kbar_3)=3`.
   - `phi(P6)-phi(Kbar_3)=18/61 = 0.295081967213... > 0` — **strict violation of `P6 <= Kbar_3`**.

## Method / exact certificates

- **Weights.** `w_v = c4_v^3 / c5_v^{223/100}` with exact integer `c4,c5`:
  `P3: c4=[9,17,9], c5=[21,41,21]`; `C4: c4=[21,21,21,21], c5=[61,61,61,61]`;
  `P6: c4=[9,18,19,19,18,9], c5=[21,46,51,51,46,21]`; `C7: c4=[19], c5=[51]`;
  `Kbar_2,Kbar_3: c4=c5=[1,...] => w=1`.
- **Exact algebraic/rational enclosures.** Every weight is bracketed by exact rationals via integer arithmetic: with `a = floor((c5^223 * 10^(100k))^(1/100))` (`k=24`), `a^100 <= c5^223 10^(100k) < (a+1)^100`, so `L=a/10^k <= c5^{223/100} <= (a+1)/10^k = U` and `c4^3/U <= w <= c4^3/L`. Interval arithmetic on these brackets then gives the exact-value intervals in `output.json` (width < 1e-24), and certifies every strict comparison. Example exact integer check: `C4: w<1 ⇔ 21^300 < 61^223` (True).
- **P3** (perfect/bipartite, so `QSTAB=STAB` and `C(P3)=D_w STAB° ∩ STAB°`): `r*=w0/2` with `w0=9^3*21^{-2.23}`; primal `x=(1/2, w0/(2w1), 1/2)`; dual chain `2r <= w0(x0+x2) <= w0`. Then `phi(P3)=2/w0=2*21^{2.23}/9^3`.
- **C4** (perfect): `r*=w/2`, primal uniform `x=(1/2)^4`, dual `2r <= w(x0+x2) <= w`; `phi(C4)=2/w=2*61^{2.23}/21^3`.
- **P6** (bipartite/perfect): `r*=1/(2/w0+1/w2)`, `w0=9^3*21^{-2.23}`, `w2=19^3*51^{-2.23}`; primal `x=(r*/w0,r*/w1,r*/w2,r*/w2,r*/w1,r*/w0)` with `w1=18^3*46^{-2.23}`; dual chain from the independent set `{0,2,5}`: `r(2/w0+1/w2) <= x0+x2+x5 <= 1`. Exact bracket checks confirm `r*` beats the other LP candidate bounds `1/(1/w0+1/w1+1/w2)`, `w1/2`, `1/3`. Then `phi(P6)=2/w0+1/w2=2*21^{2.23}/9^3 + 51^{2.23}/19^3`.
- **Kbar_2/Kbar_3:** `w=1`, `QSTAB^o=simplex`, `STAB^o=simplex`, so `C=simplex`, `max min x_v=1/m`, `phi=m=2,3` exactly.
- **Numeric LP cross-check:** the Round-1 W04 corner LP (independent reimplementation on maximal cliques / maximal independent sets + uniform-radius variable, HiGHS) gives `2.436977360452`, `2.068510089292`, `3.373720863911`, `2.0`, `3.0`, matching the exact intervals to 1e-12.
- **MS-QUAD support enumeration:** exact `Fraction` Gaussian elimination over all `2^n-1` nonempty supports; for `P6` all 63 supports are nonsingular and yield 3 exact KKT candidates; the minimum is `61/201`, attained on support `{0,1,2,3,5}` at `x=(49/201,7/67,7/67,49/201,0,61/201)`. Direct check: `sum x=1`, `x^T M x=61/201`, `(Mx)_i=61/201` on support and outside value `440/1407 > 61/201` (KKT holds). For `Kbar_3` the unique KKT candidate is uniform `x=(1/3,1/3,1/3)` with `q=1/3` (also Cauchy–Schwarz `x^T x >= 1/3`). Exact comparison `201/61 - 3 = 18/61 > 0`.

## Files

| File | Content |
|---|---|
| `script.py` | Self-contained deterministic reproduction (exact integer/rational brackets, HiGHS LP cross-check, exact Fraction KKT support enumeration); writes `output.json`. |
| `output.json` | All exact intervals, integer power checks, LP values, co-hom violation margins, MS-QUAD KKT candidates and exact minimizers. |
| `README.md` | This note. |
| `submission.json` | Machine-readable submission. |

Reproduce: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`.

## Hash-level key numbers

| Quantity | Exact / interval | Assigned decimal | Match |
|---|---|---|---|
| `phi(P3)` | 2.436977360451807254066428406... | 2.4369773605 | 10-dp round |
| `phi(C4)` | 2.068510089292281096281390303... | 2.0685100893 | 10-dp round |
| `phi(P6)` | 3.373720863910995344582690638... | 3.3737208639 | 10-dp round |
| `phi(Kbar_2)` | 2 exactly | 2 | exact |
| `phi(Kbar_3)` | 3 exactly | 3 | exact |
| `phi(C7)` | 3.278602262107158316806917806... | 3.2786022621 | 10-dp round |
| `q(P6)` | 61/201 exactly | — | exact |
| `q(Kbar_3)` | 1/3 exactly | — | exact |
| `phi(P6)-phi(Kbar_3)` | 18/61 = 0.295081967213... > 0 | — | exact |

## Stop-time incidental note (not part of the assigned reproduction)

Before the 19:20 EST redirect stopped PO-1/PO-2 searches, a numerical vertex-pair search over vertices of `C(C7)` (HalfspaceIntersection) and weighted independent sets of `C7 boxtimes C7` (HiGHS MILP) observed `max alpha_w = 1.018240170 > 1`, i.e. a candidate PO-1 tensor-closure violation on `C7 x C7` (the Round-1 object also has explicit C7/C17 counterexamples per the redirect). This was not finalized into an exact certificate because the redirect ordered search stopped; recorded only in `output.json:incidental_stop_note`.
