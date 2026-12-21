# c7-e-w5 — Phase 9: vertex characterization of P_n and positive-gap thresholds

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-92` (phase 9).
**Harness status:** `PASS`, **5/5 checks** (`outputs/ptc_phase9_report.json/.txt`).
**Status:** `partial` — vertex characterization of `P_n=ker R_n∩Δ` verified
(the exact box-character rank criterion and known points); positive-gap
implication `H≥L_n+c n ⇒ TRMI(c/lnθ) ⇒ conditional Theta<theta` re-verified
with thresholds `c(β)=β lnθ` and candidate `c_i=Δ_i` table. No proof of any
positive universal `c` (or entropy gap) and no new certified-global
counterexample in phase-9 artifacts at run time.
**No finite-only Theta claim; EOH out of scope; corridor unchanged.**

---

## 0. Deliverables and run command

| Path | Purpose |
| :--- | :--- |
| `scripts/ptc_core.py`, `scripts/exact_cert.py`, `scripts/renyi_cert.py` | verified exact rational/interval core reused from phases 1–8 |
| `scripts/phase9_harness.py` | deterministic phase-9 harness: vertex box-rank criterion, positive-gap thresholds/c-table, member-claim audit |
| `outputs/ptc_phase9_report.json` / `.txt` | report (PASS, 5 checks; vertex tests, thresholds, c-table, audits) |
| `README.md`, `submission.json` | this note and machine-readable submission |

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase9_harness.py
```

Pinned Python 3.15.0, numpy 2.5.4, scipy 1.18.1; deterministic; no RNG,
network, installs, pycache. All writes inside this member dir.

Labels: **EXACT** rational/algebraic; **ANALYTIC** proof/exact criterion;
**NUMERIC** double-precision/SVD evidence; **CONDITIONAL** on unproved gap;
**OPEN** unproved.

Constants: `u1=.5549581320873712`, `theta=3.3176672073940954`,
`lnθ=1.199261887580058`, `ln7=1.9459101490553132`,
`delta0=(2/3)ln7−lnθ=.098011545123484`, `β0=.081726557092`.

---

## 1. Vertex characterization of P_n = ker R_n ∩ Δ [ANALYTIC criterion + numeric rank checks]

Let `B={0,±1,±2}⊂F7` (`B={0,1,2,5,6}`, `|B|=5`), so `|B^n|=5^n`.
`P_n={p∈Δ: p∈ker R_n}` equals the set of global minimizers at u1.
Fourier characterization:
`p∈ker R_n ⇔ \hat p(k)=0` for all frequencies `k∉A`, where
`A={0}∪{k: some coord k_i∈{3,4}}`; equivalently `\hat p(k)=0` for all
`k∈B^n\{0}`. Because `B^n` is symmetric, this is also the condition that
`p` be orthogonal to the box characters `χ_b(x)=ζ^{b·x}` for `b∈B^n\{0}`.

**Exact criterion.** For `p∈P_n` with support `S`, `T=|S|`, define the
`5^n×T` evaluation matrix
`E_S[b,x]=ζ^{b·x}` (`b∈B^n`, `x∈S`), and `V_S` its submatrix with `b≠0`
(rows `b∈B^n\{0}`). Then
```
p is a vertex of P_n
  ⇔ rank(E_S)=T
  ⇔ rank(V_S)=T−1 and the unique nullvector of V_S is strictly positive
    (normalized by sum p=1);
in particular T ≤ 5^n.
```
Reason: `P_n={p≥0: Vp=0, 1^Tp=1}`. If `rank(E_S)<T` (equivalently
`rank(V_S)<T−1` or the nullvector not unique/sum-zero), there is nonzero `v`
supported on `S` with `Vv=0, 1^Tv=0`, so `p±εv` is feasible for small `ε`
and `p` is not a vertex. If `rank(E_S)=T`, the columns are independent, the
solution `E_S p_S=e_0` is unique, and if positive it is a basic feasible
vertex. `E_S` adds the `b=0` all-ones row to `V_S`; the two rank conditions
are equivalent when `p>0`.

**Known-point tests** (numeric SVD; entries from phase-5 w1 p1 formula and
n2_minimizers p2 vector; `p1` support5, `p2` nonuniform support21):

| point | n | T | rankE | rankV | min sv(E) | `E p_S=e0` res | vertex? |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| n1 p1 | 1 | 5 | 5 | 4 | .8678 | 1.3e-15 | **yes** |
| n2 p2 (nonlinear) | 2 | 21 | 21 | 20 | 2.140 | 2.6e-15 | **yes** |
| n2 p1⊗p1 | 2 | 25 | 25 | 24 | .7530 | 1.3e-15 | **yes** |
| n3 p1³ | 3 | 125 | 125 | 124 | .6534 | 1.3e-15 | **yes** |
| n3 p1⊗p2 | 3 | 105 | 105 | 104 | 1.858 | 2.6e-15 | **yes** |
| n3 hyperplane p_H | 3 | 49 | 49 | 48 | 7.000 | 1.0e-15 | **yes** |
| n1 uniform | 1 | 7 | 5 | 4 | 2.646 | 7.7e-16 | no |
| n2 uniform | 2 | 49 | 25 | 24 | 7.000 | 8.2e-16 | no |
| n3 uniform | 3 | 343 | 125 | 124 | 18.52 | 1.9e-15 | no |

- **n=2 p2 is a nonlinear, nonuniform vertex** (`support21≤25`, `rankE21`,
  `rankV20`; weights min .00744, max .08443). Thus the linear-code polynomial
  method is not exhaustive.
- n=1 uniform (support7>5) and n=2/n=3 uniform (support49>25,343>125) are
  interior points, not vertices: `rankE=5^n<T`.
- `T` can be much less than `5^n` (p2 T21<25; hyperplane T49<125); rank count
  alone gives only `T≤5^n`, not the desired `T≥7^{2n/3}`. Entropy is concave,
  so min entropy over `P_n` is at a vertex, but this does not prove a lower
  entropy/norm bound.

**Limitations/corrections:** Rank checks are numeric SVD; residual and rank
separation are clear (vertex min singular values ≥.65; uniform deficiency is
large), but this is not a formal rank certificate for all n. The vertex list
is not exhaustive (n=2/3 may have other vertices); w2's `01_vertex_search.py`
had no output at audit time. The exact criterion is analytic; testing known
points is numeric. p2 weights are double data from phase-5 w1 output.

---

## 2. Positive-gap implication and thresholds [EXACT reductions]

**Implication.** Suppose for all window global minimizers
`H(p)≥L_n+c n` for some universal `c>0`. Then
`Δ_n=(H−L_n)/n≥c`. Since `I_q/n=L_n/n−Λ_n ln(1/s)≤ln theta`,
```
beta I_q/n = (c/ln theta)(I_q/n) ≤ c ≤ Δ_n,   beta=c/ln theta>0.
```
Hence `TRMI(beta)` holds; the Phase-7 conditional integration then gives
`Theta(C7)≤theta exp(−∫_{u1}^{3/5}x_beta(s)ds/s)<theta`.
This is conditional on the gap; no unconditional claim.

**Thresholds `c(β)=β lnθ`** (rational-interval `lnθ`):

| beta target | c_min=β lnθ |
|---|---:|
| 1/32=.03125 | .037476934 |
| .005=1/200 | .005996309 |
| .05=1/20 | .059963094 |
| 1/16=.0625 | **.074953867** |
| .0817 | .097979696 |
| β0=.081726557 | **.098011545 =δ0** |
| .09=9/100 | .107933569 |
| 1/8=.125 | .149907735 |

**Candidate `c_i=Δ_i=(H_i−L_i)/n`** (from phase-8 entropy table; exact rows
and numeric u1 rows):

| candidate | c_i | β_i=c_i/lnθ | passes c≥.074954 (1/16) | passes c≥δ0 (β0) | passes c≥.149908 (1/8 sufficient) |
| :--- | ---: | ---: | :---: | :---: | :---: |
| u1 hyperplane | **.098011545** | .0817265 | yes | **=δ0** | no |
| H deform s=.6 (non-global) | .119690689 | .0998036 | yes | yes | no |
| S62 | .139678770 | .1164706 | yes | yes | no |
| S65 | .149998454 | .1250756 | yes | yes | yes |
| p* | .162790203 | .1357420 | yes | yes | yes |
| n2 S20 | .181535178 | .1513724 | yes | yes | yes |
| n1 BranchA | .330530804 | .2756119 | yes | yes | yes |
| n4 p2⊗p2 | .181535178 | .1513724 | yes | yes | yes |
| u1 p2 | .224005244 | .1867859 | yes | yes | yes |
| u1 p1⊗p2 | .258795462 | .2157956 | yes | yes | yes |
| u1 p1³ / p1⊗p1 | .328375897 | .2738150 | yes | yes | yes |
| u1/n2/n3 uniform | .746648261 | .6225898 | yes | yes | yes |
| crystal n2 s=.7 OUTSIDE | .070726858 | .0589753 | **no** | no | no |
| s=1 n2 code10 OUTSIDE | 0 | 0 | **no** | no | no |

All 28 window candidates in w4 `c_table` have `c_i≥.0980115451` (min at u1
hyperplane); outside crystals have c down to `.069889` at s=.95 and
`s=1` code c=0. Thus the positive-gap form with c≥lnθ/16 would cover all
known window candidates and fail outside; **no proof of any c>0**.
Note `c≥β lnθ` is sufficient, not necessary for TRMI(β): S62 c=.139679 fails
c≥lnθ/8 but its TRMI(1/8) ratio .127298 holds (because `I_q/n<lnθ`). The
u1 hyperplane c=δ0 exactly is sharp for the β0 gap route.

Phase-7 conditional Theta bounds (unchanged, conditional): β=1/16
`Theta≤3.3141480544`; β0 `≤3.31277934`; β=1/32 `≤3.31613648`; β=.005
`≤3.31748379`; β=.09 `≤3.31216156`.

---

## 3. Phase-9 member claim audit

- **w1 `second_moment_bound.json`:** 10 rows; mean-only bound `q_x≤1−Λ`
  fails S62/S65; Paley–Zygmund/two-moment LP bounds using actual `E_q[a²]`
  pass all tested points incl hyperplane; no universal improved `E[a²]`
  bound proved. Consistent; sufficient upper bound isolated only.
- **w1 `second_moment_thresholds.json`:** thresholds for E2 where two-moment
  LP q0 bound equals qx threshold. **Audit correction:** w1 note says
  "actual E2 below threshold at all tested points", but **p1 u1 is an
  exception**: `E2_actual=.234113 > E2_threshold=.054809` (headroom −.1793).
  The PZ/LP qx bound still passes at p1 (.765887≤.927786), so no violation of
  the bound; only the note overstates. Other 9 rows actual E2 below threshold.
- **w1 `entropy_gap_capcollision.json`:** cap+collision `minH` exceeds target
  at all 6 tested points; needs universal collision bound `q_x≤Q_cap(m)` or
  H2 floor; no proof/counterexample.
- **w3 `02_pz_moment_test.json`:** 16 rows; PZ bound ≤target17 at all 16;
  trivial `E2≤nE` bound fails target17 at 5 rows (phase0 n3 minimizers,
  S62, S65); PZ target23 fails at 3 rows (phase0 n3 .6, S62,S65); sufficient
  lemma `E_q[a²]≤μ²/(1−m^{1/16})⇒q_x≤m^{1/16}` stated unproved. Consistent.
- **w4 `c_table.json`:** 28 window candidates all c_i≥.0980115451 (min u1 H);
  no window c≤0; outside crystals c down to .069889 (s=.95), s=1 c=0;
  matches our c thresholds.
- **w4 `targeted_checks.json`:** support H (49) constraint rows249, rank49,
  nullity0 → only uniform with support⊆H; n2 FISTA 7 numeric points and u1
  n3 mixtures all positive entropy/norm/qx margins; numeric evidence only.
- **w2 `01_vertex_search.json` (late output):** sampled/enumerated vertices:
  n1 7 (support5, 0 violations); n2 825 unique vertices, supports 22–25
  (distribution 22:3,23:37,24:126,25:659), min H=2.89899, max norm ratio
  `.78428`, 0 violations, support_below_floor 0; n3 470 vertices supports
  123–125, min H=4.46495, max norm ratio `.62593`, 0 violations; n4 896
  linear-coset points support343, 0 violations. **Caveat:** known exact n2
  nonlinear vertex p2 has support21 < w2 support_min22, so w2 did not sample
  p2; n3 hyperplane support49 also not sampled (w2 n3 supports123–125).
  Enumeration is nonexhaustive; our rank test covers p2/pH explicitly.
- **w3 `01_face_vertex_structure.json`:** box identity
  `<p,K_B p>=Σ_{B^n}|\hat p|^2=1` on face; known p1,p2,H satisfy H/norm
  floors; n2 80 LP vertices supports23–25 pass; cap-only extremum example
  (n3,T49) gives `H_cap_min=3.60712<floor3.89182` (`H_below_floor=True`),
  showing atom cap alone cannot prove H floor; support bound
  `T≥7^{2n/3}` does not imply `H≥lnT`; no proof/counterexample.
- **No new entropy-gap proof and no new certified-global counterexample** in
  phase-9 w1–w4 artifacts audited at run time. Phase-6/7/8 refutations and
  conditional bounds remain.

---

## 4. Positive / negative steps and open items

**Positive (verified):**
- Exact vertex criterion via box-character evaluation matrix `E_S[b,x]`:
  `rank(E_S)=T` (equiv `rank(V_S)=T−1`, unique positive nullvector),
  `T≤5^n`; tested on 6 known vertices including nonlinear n2 p2 and n3
  hyperplane; uniform points correctly non-vertices.
- Positive-gap implication `H≥L_n+c n ⇒ TRMI(c/lnθ) ⇒ conditional
  Theta<theta`; threshold table `c(β)=β lnθ`; 28-row candidate c table
  all window c≥.0980115451, outside failures; u1 hyperplane c=δ0 sharp.
- Phase-9 member tables/audits consistent (with correction to w1 p1 E2 note
  and w2 vertex output absent).

**Negative / open:**
- No proof of any positive universal c>0, nor of H≥(17/16)L_n, H≥(2/3)nln7,
  or face norm floor; vertex characterization gives only support≤5^n and
  concavity, not entropy/norm lower bound. Nonlinear vertices (p2 at n=2)
  preclude a purely linear-code proof.
- Vertex rank tests are numeric SVD and list not exhaustive; p2 weights from
  double precision; no exact rank certificate for all n.
- No certified-global counterexample found; phase-6 refutations remain:
  TRMI(1/8) false at u1 hyperplane; all-KKT/SOSC false at s=.6. Corridor
  unchanged `3.2588407547461085≤Theta≤3.3176672073940954`.
- Global optimality n=2 s<1, n=3, n=4 open; K1 n=2 gap .52746%; no
  finite-only Theta claim; EOH out of scope.

**Cleanest target:** prove any positive linear entropy gap
`H(p)≥L_n+c n`, e.g. c=δ0 via H≥(2/3)nln7, or the weaker c=lnθ/16; the
sharp known window minimum is c=δ0=.0980115451 at the u1 hyperplane, and
c=lnθ/16=.074953867 suffices for TRMI(1/16). u1 face vertices (n=2 p2 etc.)
must be handled beyond linear-code/Fourier polynomial arguments.

---

## 5. Provenance

Read-only: phase-9 `PHASE9_BRIEF.md`, `PHASE8_SYNTHESIS.md`; phase-0
`n3_pstar_exact.json`; phase-5 w1 `n2_minimizers.json` for p2;
phase-8 w5 report entropy table; phase-9 w1 outputs (`second_moment_bound`,
`second_moment_thresholds`, `entropy_gap_capcollision`), w3
`02_pz_moment_test.json`, w4 outputs (`c_table`, `targeted_checks`). All
outside files read-only; no writes outside this member dir; no
git/installs/network/pycache.
