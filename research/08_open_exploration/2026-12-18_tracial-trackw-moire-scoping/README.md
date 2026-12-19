# Scoping: Tracial n=4 vs Track W type-LP, and the aperiodic/moiré construction frontier

| Field | Value |
| :--- | :--- |
| Status | **closed scoping note — no compute launched** |
| Started | 2026-12-18 |
| Question | Which upper-bound front is runnable first (Tracial n=4 or Track W's type LP), and is there a known obstruction to multi-coset/moiré packings beating the C23 floor? |
| Inputs | `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/`, H22-001, W-01, Stage 20/36/37/38 records, `docs/OPEN_PROBLEMS.md` |

## 0. Bottom line

- **Do not launch Tracial n=4 as originally motivated.** The old Aitken estimate
  `3.3126 < theta` used only n=1..3. Later record has a **valid feasible point at n=4
  with value 121.130202**, root `3.31751664`, only `1.51e-4` below theta
  (`theta^4 = 121.152193`). CLARABEL's n=4 result was a `NumericalError` and invalid;
  tight SCS was infeasible; the heuristic SCS dual ~121.2349 lies above theta^4 (also
  invalid). So `Tracial_NC(C7^4) vs theta^4` is still open but the data jumped to
  theta, and Aitken on n=2..4 is 3.3676 > theta. It is not a clean first run.
- **Track W's D5 wr S_n type LP at n=2,3 is calibration-only.** H22-001 proves the
  nearest n=2,3 rational types to `p*` are degenerate (`lambda=0`); the first positive-lambda
  rational type sits at n=23 `(16,1,0,0,6)` (`lambda=.12482`), and no full-support
  type appears until n>64. At n=2,3 exact alpha is already known, so no LP can improve it.
  The n=2,3 LP can validate the uniform-C5 calibration `sqrt(5)^n`, but cannot test p*.
- **No universal obstruction to multi-coset/moiré packings beating C23 is known.**
  The general infinite-state/aperiodic family is explicitly open. What exists are
  obstructions to several structured classes: fixed-sublattice periodic multi-cosets
  (Thm D2.1 all-or-nothing amplification), period-2 Mackey/BHMN shifts (zero cavities),
  bounded-complexity block grammars (periodic maximizer), fixed-codimension compact
  torus windows (cannot reach theta). A growing-beat-period / growing-complexity
  construction falls outside those, in the open class.
- `NonPerronBarrier.lean` is **not** a barrier to beating C23 and is not something a
  construction "breaks": it proves no integer matrix can have dominant real eigenvalue
  exactly `theta^d`. An aperiodic family beating C23 would not contradict it (nor does
  it need to reach theta).

## 1. Tracial_NC(C7^4): the premise is outdated

The old trajectory 3.000000, 3.2095747, 3.278639 comes from n=1,2,3 (the n=2 number
was corrected from 10.30141420 to 10.30136962). Aitken on n=1..3 gives 3.312586 <
3.317667. But later rounds of the same seat (`rep_tracial_quantum`) produced:

| n=4 fact | value |
| :--- | ---: |
| CLARABEL `r3_n4_result.json` | `status=NumericalError`, value 124.28621, 11380.9 s — **invalid** |
| full-matrix check of CLARABEL x | `M eigmin=-0.00643`, `L eigmin=-0.00389` |
| tight SCS `r5_scs_tight_result.json` | 121.23492047, 3849.6 s, but block `mineig=-7.19e-5`, equality residual 3.1e-8 — **infeasible** |
| SCS dual | b^T y=121.234297, block eigmin ~-1.5e-13, but dual residual ||A^T y+c||2=.0432 — **not certified** |
| new feasible point `r7_penalty.py` | **121.130202** (blocks PSD, eq=0, min rho2>0) |
| `theta^4` | 121.152193 |
| root of feasible point | 3.31751664 (theta=3.31766721) |
| Aitken on n=2,3,4 roots | 3.367587 (now above theta) |

So `Tracial_NC(C7^4)` is in `[121.130202, upper unbounded/certified?]`; the exact
upper side is not proved, and the SCS heuristic (invalid point) was slightly above
theta^4. But the **lower bound alone** already sits within `0.018%` of theta^4. To
prove `L_NC<theta` one would need `Tracial_NC(C7^n)<theta^n` for all n, including n≥5;
n=4 gives no headroom. This is not a good use of a big solve.

Cost/status, for the record: after B4-Wedderburn the reduced n=4 SDP had 3,192
variables, 38 PSD blocks (19 anchored + 19 bordered), max block 60, svec 20,072.
CLARABEL ran 11,380.9 s and ended `NumericalError`; tight SCS ran 3,849.6 s and ended
infeasible. A retry would require a rescaled bounded reformulation; but given the
value already found, it is not the first thing to run.

## 2. Track W: D5 wr S_n fixed-type LP — what it can and cannot test

Step-21 S1 (T1b) suggested building the D5≀S_n-symmetrised type LP at n=2,3 for C5
“with the type margin p* fixed”, calibrated to sqrt(5)^n at uniform P. H22-001
explicitly says it was **not built**, and why:

- nearest exact n=2 type: `(1,0,0,0,1)/2`, L1 distance `.4655` from p*, lambda=0, type class K2, H_f=1, alpha=1.
- nearest n=3 type: `(2,0,0,0,1)/3`, L1 `.1322`, lambda=0, type class K3.
- first rational type with positive lambda: n=23 `(16,1,0,0,6)`, lambda=.12482;
  n=30 `(21,1,0,0,8)` .10465; n=50 .16344; n=60 .14255; n=64 .13562; no full-support
  nearest type for n<=64.
- n=2,3 exact alpha is known; no LP bound can improve a type class there. A D5 wr S_n
  type LP at n=2,3 is therefore a **method/calibration test**, not a probe of p*.

Is the ordinary weighted-C5 Delsarte type-LP known theta_w-tight? The record is
inconsistent: W-01's prose lists “ordinary Delsarte type-LP” among theta_w-tight
objects, while H22-001 only cites HTS, theta*, minrk* as >= theta_w and did not build
the Delsarte type-LP. I found **no actual weighted-C5 type-LP computation** in the
archive. So it is not safe to say this particular LP is already proved theta_w-tight;
but it is also not informative at n=2,3 because of the type-distance issue.

A serious fixed-type test needs a rational type close to p* (n≈23 or larger) or a
continuous weighted type-LP defined directly with marginal p*. That is a new object to
scope (dimensions not estimated yet), not the proposed n=2,3 run. If the type-LP is
the ordinary Delsarte LP, it may still be theta_w-tight — unresolved.

**Scoping verdict:** the cheap run (uniform C5 + n=2,3 type LP) can be built and would
be a useful code/calibration check, but it cannot answer whether C(C5,p*)<lambda.
Neither proposed upper-bound front is a clean decision run: Tracial n=4 is dominated by
a near-theta lower bound and a costly ill-conditioned SDP; Track W at n=2,3 sees the
wrong types. The honest next task is a definition/size study of a p*-adjacent type LP
(or a continuous-type variant), not a big compute.

## 3. Multi-coset / moiré packings: what is obstructed and what is open

**Open status.** `docs/OPEN_PROBLEMS.md` lists “Infinite-State / Aperiodic Non-Perron
Asymptotic Families” as genuinely unclosed; no theorem forbids all multi-coset or
aperiodic/moiré families from beating C23.

**Structured no-gos in the record:**

1. **Fixed-sublattice periodic multi-cosets — all-or-nothing amplification.**
   Stage-20 Thm D2.1: in a periodic multi-coset union `⋃_{a=1}^K (L+t_a)` in `[0,7)^d`,
   any one nonzero coset-pair conflict `c_ab >=1` produces `|L|` simultaneous edges
   across all translates, preventing sparse-defect absorption whenever `c_ab>0`.
   Stage-37 P2_3 tested fixed-sublattice cosets at d=3,4: `L14×2` d=3 yields
   `L_min=3.5028 >3.5` (marginal fail), d=4 families `4.00..4.76`; no beat. (d=2
   `L5×2` gives exactly the 10-code; not a macroscopic gain.) This applies to fixed
   lattice + fixed finite coset shifts, not to arbitrary twisted/layer-dependent shifts.
2. **Period-2 Mackey/BHMN dislocations — zero cavities.** Stage-36 Thm T36-2.4: every
   period-2 Keller/Mackey/BHMN shift yields a valid `3^d`-cube packing with **zero**
   unblocked cavities in the torus. To beat `3^d` shifts must break period-2 parity.
3. **Bounded-complexity aperiodic block grammars — periodic maximizer.** Step-20 seat
   psiC Theorem C: a block arrangement over a finite alphabet with fixed finite-range
   gluing energy has a periodic maximizer (max-mean cycle); quasiperiodic arrangements
   do not beat their best periodic approximant. So aperiodicity only helps if the
   alphabet or interaction range/complexity grows without bound.
4. **Fixed-codimension compact-torus windows cannot reach theta.** Stage-38 D3: a
   cut-and-project window with fixed internal dimension k=O(1) is encoded by a
   finite-state transfer matrix of size <=q^k; by NonPerronBarrier no such fixed-k
   window can have rate theta. (This does not rule out beating C23 at finite d.)
5. **Continuous torus searches did not produce a beat.** Stage-12 continuous MD found
   the det=10 moiré lattice `L10` with d_min=2.10 at d=2 (10 points, — not an
   improvement) and `det=11` traps in 3D; snapping to Z7 gives many seam conflicts;
   no continuous run beat 108/367/1109/3686. Stage-37 multi-coset shifts jammed.
6. **Fixed finite block/factor banks** are capped by the finite-dimension theta value
   (e.g. `H6` theta_w^{1/5}=3.2593165, only 4.76e-4 above C23); beating C23 needs a
   genuinely new block or unbounded complexity.

**What is NOT ruled out:** a multi-layer/moiré construction with growing beat period
and growing complexity (layer-dependent/twisted shifts, non-fixed lattice, unbounded
alphabet/range, hierarchical seam-wrapping). No record theorem forbids it. It is also
not known how to build one; the general aperiodic frontier is open.

**On NonPerronBarrier.** The Lean theorem says no integer matrix `M` can have
`theta(C7)^d` as its dominant real eigenvalue (a conjugate with larger absolute value
exists). It does not say every aperiodic family is ≤C23, and an aperiodic construction
beating 3.25884 would not contradict it. “Breaking NonPerronBarrier” is therefore the
wrong target; the construction-side target is simply a family beating C23.

## 4. Recommendation (no compute launched)

1. Do **not** rerun Tracial n=4 with the old Aitken rationale; the existing record
   already has `TN4≥121.130202` (≈theta^4) and a badly conditioned SDP.
2. If we want a cheap first *code* task, build the D5≀S_n type-LP at uniform C5
   (verify sqrt5^n) and at n=2,3 (verify it reproduces exact alpha); use it to fix
   definitions/parameters. Do not interpret it as a p* test.
3. The real Track W task is a p*-adjacent type LP (n≈23 first positive-lambda type, or
   a continuous weighted-type formulation). Scope its variable count and exact
   definition before any solve.
4. On the construction side, the record's full aperiodic/no-go boundary is as above;
   a two-layer growing-beat-period construction is in the open class, with specific
   periodic/coset/period-2 classes already obstructed. It is worth a *design* step, not
   yet a big compute.
