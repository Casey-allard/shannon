# W5_G2IN — Wave 5: G2 type-I formalisation and type-N rational box tree

**Timeline:** tree-bba8c42c2ad1a828 · task w5-g2in  
**Shared task:** task-50 (claimed; completing with this file)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE5/W5_G2IN.md` only. No commit. No other repository file modified.  
**Corridor:** unchanged. This file makes **no corridor claim**, **no admission claim**, and **no G2 PASS claim**.

**Inputs read:** `WAVE4_INTEGRATION.md` (full; especially §3.3, §5.2, §6 W5-08 row), `WAVE3_INTEGRATION.md` §6 (W4-04 row, line 298), `WAVE2/W2-CH01.md` (§1, §2, §6, §7, §9), `WAVE1/W1_SPEC.md:84-120` (W1-SPEC-01), `WAVE1/W1_TCS.md:120-163` (W1-TCS-02), `research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md`, `research/07_mechanism_campaigns/c7_discovery_lab/checks/c1_exact_attempt_status.json`. Read-only data: `/tmp/m1-global-cert/` on wick. All new scripts live only in `/tmp/w5g2in/` on wick (CPU).

---

## 0. Bottom line

1. **Type-I is still a definition obstruction; one chosen interpretation is stated and only its r=1 case is proved/run.** The record's type-I predicate (`E_s` copositive, rank ≤ r, `sign-constrained on its r-dimensional support`, equivalently an `augmented K2 + rank-r cone` attaining `m_cand`) is undefined (W2-CH01 §6). I adopt, as a clearly labelled chosen interpretation (I-A), the literal rank-r copositive correction `m_I(r,s) = sup{m : W_s^{⊗2} − m J_49 = S + E, S ∈ K2, E ∈ COP_49, rank E ≤ r}`. For **r=1** this is provably exactly `K2*(s)` (rank-1 copositive ⇒ PSD ⊂ K2), at s=.60 `0.093122280...` — a vacuous kill, not a genuine scan. For **r=2..6** the constraint set is a nonconvex rank-constrained copositive cone with no SDP/graph-representable formulation; no r=2..6 optimum was run, so neither W5-08 edge is met (no `live`, no `kill`). The natural convex PSD-rank reading is vacuous for all r (`PSD ⊂ K2`, W2-CH01:123). The original obstruction and the r≥2 obstruction are recorded in §2.
2. **Type-N: an exact rational box covering tree certifies the recorded two-phase S21/S20 branch over the whole window `[u1, 3/5]`.** The tree has 162 leaves: endpoint leaf `[u1, 111/200]`; 32 equal rational boxes covering `[111/200, 1127/2000]` (S21); one switch leaf `[1127/2000, 1409/2500]` containing the unique support-drop root `s*`; 128 equal rational boxes covering `[1409/2500, 3/5]` (S20). Every bulk leaf is certified by exact-rational Sturm root counts (`sympy Poly.count_roots` over QQ) of 70 (S21) / 69 (S20) reconstructed polynomials: 21/20 leading principal minors of `W_SS`, all weight numerators, all off-support slack numerators — zero roots on the closed box and positive midpoint. The endpoint leaf uses the exact cubic `u1^3 − 2u1^2 − u1 + 1 = 0`; the switch leaf uses the exact common degree-34 polynomial of `u48` and `g48` with its single root in `[1127/2000, 1409/2500]`. A fresh replay script prints `VERIFY TREE PASS`.
3. **What this adds and what it does not.** It makes the recorded branch-validity statement an explicit finite rational covering tree and repairs the endpoint/switch bookkeeping. It does **not** prove G2: the tree only certifies the recorded branch leaves, not a partition of the full KKT cell or the whole simplex. No other point with value below `m_cand` is known (there is no KILL), and W5-08's `N PASS = complete rational covering tree proves G2 all-s` is **NOT met**. G2 remains OPEN. No corridor movement.

---

## 1. Setup and what W5-08 asks

From `WAVE4_INTEGRATION.md:309` (W5-08): *“Define admissible type-I cone E_s and run r=1..6; extend the s=3/5 rational leaf to rational boxes over s in [u1,3/5], including S21/S20 switching and support-drop boundaries. | I live if optimum reaches m_cand-1e-8; kill I branch if all r<=6 stay at <=K2*+1e-7=0.093122281; if undefined record definition obstruction. N PASS = complete rational covering tree proves G2 all-s; KILL = feasible x/s below m_cand.”*

Definitions (W2-CH01 §1.2, W1-TCS-02 §3.1): `W_s = I_7 + s A(C_7)`, `W_s^{⊗2}` is 49×49; `u1 = 1/(2 cos(π/7)) = 0.554958132087371...`;
`S20 = [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]`, `S21 = S20 ∪ {48}`; `s*` is the unique zero of `u48` in `[0.5635, 0.5636]` (prior isolation `[0.5635461759667167, 0.5635461759667169]`, G2_BRANCH_VALIDITY:25-29); `m_cand(s)` is the two-phase branch value: on support S, `u = W_SS^{-1}1`, `D = 1^T u`, `m_S = 1/D`, `p_S = u/D`; S21 on `[u1,s*]`, S20 on `[s*,3/5]`.
The exact s=3/5 seed leaf (W2-CH01 §2, author-exact): `m = 143104/1534511 = 0.09325707016762995`, min p on S20 `= 0.002276783939639403`, max on-support residual 0, min off-support slack `51358/7672555`, min tangent LDL pivot `1651237276/5361238125`, min W_SS LDL pivot `385024/1294375`.

---

## 2. Type-I: chosen interpretation, r=1 result, r=2..6 definition obstruction

### 2.1 The record's type-I predicate is undefined

W1-SPEC-01 (`WAVE1/W1_SPEC.md:92`) says: *“For every s∈[555/1000, 3/5] there exist r≤6, a symmetric 49×49 matrix E_s of rank ≤r, and an element S_s of the degree-8 Parrilo/SOS cone K2 such that”* `C_s = S_s + E_s` *“with E_s copositive on ℝ⁴⁹₊ and sign-constrained on its r-dimensional support”*. W2-CH01 §6 already records the obstruction: `S_s` is not a 49×49 matrix in a degree-8 SOS cone; `sign-constrained on its r-dimensional support` is undefined; the natural convex reading (`E_s ⪰ 0` rank ≤ r) is vacuous because `PSD ⊂ K2` and `K2 + PSD = K2`, so the augmented dual stays at `K2* ≈ 0.093122280` at s=.60 for every r; a genuinely indefinite copositive `E_s` is a nonconvex bilinear object with no recorded formulation (W2-CH01:117-126; W2-CH01:123).

### 2.2 Chosen interpretation I-A (labelled: not the original undefined type-I)

For r≥1 and s∈[u1,3/5], define the literal **rank-r copositive correction value**

`m_I(r,s) := sup { m∈R : ∃ S ∈ K2, E ∈ COP_49 with rank(E) ≤ r and W_s^{⊗2} − m J_49 = S + E }`.

(A cone variant `m_I^{cone}(r,s)` replaces `E` by `cone{E'∈COP_49 : rank E' ≤ r}`; all statements below apply to both unless noted.) This is one explicit formalisation only; the phrase `sign-constrained on its r-dimensional support` is not defined and is dropped. No claim is made that this equals the author's intended object. `K2` is the degree-8 Parrilo/SOS cone as used in W1-SPEC-01 / W2-CH01; `K2*(s)` is its dual optimum (recorded `0.093122280...` at s=.60, PHASE4).

### 2.3 r=1: exactly K2*, proved (a vacuous kill)

If `E` is symmetric of rank 1 and copositive, then `E = λ v v^T` with `λ ≥ 0` (copositivity on `x≥0` forces `λ≥0`), hence `E ⪰ 0`. Every PSD matrix lies in K2: if `E ⪰ 0`, `y^T E y = ||E^{1/2}y||^2` is SOS in y, so `(Σ y_i)^2 y^T E y = Σ_k [(Σ y_i)(E^{1/2}y)_k]^2` is SOS. Thus `E_1 ⊂ K2`, `K2 + E_1 = K2`, `m_I(1,s) = K2*(s)`. At s=.60 this is `0.093122280` ≤ `K2*+1e-7`; this is the threshold's r=1 entry only.

The natural convex PSD reading (`E ⪰ 0`, rank ≤ r) gives `m_I(r,s)=K2*(s)` for **all** r for the same reason (`PSD ⊂ K2`), so that reading kills the whole I branch vacuously; it is not a genuine test (W2-CH01:123).

### 2.4 r=2..6: definition obstruction persists; no run, no live/kill claim

For r≥2 the set `{E ∈ COP_49 : rank E ≤ r}` is a nonconvex algebraic subset of the copositive cone. No semidefinite or graph-representable description of it, nor of its dual constraints `<E,Y>≥0 ∀E∈E_r`, is recorded; optimising `m_I(r,s)` is a rank-constrained nonconvex conic problem of dimension 49. The natural inner approximations (PSD rank-r, `sym(uv^T)` with u,v≥0, DNN) are not the literal rank-r copositive class and were not substituted for it. **I did not run r=2..6.** Consequently:

- `I live` (some r≤6 optimum ≥ m_cand−1e-8): **not met / not established**.
- `I kill` (all r≤6 ≤ K2*+1e-7 = 0.093122281): **not met** — only r=1 has a value, proveably `K2*`; r=2..6 were not run.
- `if undefined record definition obstruction`: **recorded** (original predicate; and the literal r≥2 rank constraint has no tractable formulation).

This is an obstruction record, not a negative result about the nonconvex W1-SPEC-01 intent. No claim is added to the ledger.

---

## 3. Type-N: exact rational box covering tree for the recorded branch

### 3.1 Branch and seed leaf

All quantities were recomputed in `/tmp/w5g2in/` on wick. At s=3/5 the reconstructed polynomials give `D(s)>0`, all leading principal minors > 0, all 20 u-numerators > 0, all 29 S20 slack numerators > 0 (matching W2-CH01 §2 exactly). The leaf containing s=3/5 in the tree below is `[191909/320000, 3/5]` (S20). The exact W2-CH01 seed numbers quoted in §1 are unchanged and are not re-derived here beyond positivity.

### 3.2 Exact polynomial families and reconstruction

For support S let `D(s) = det W_SS(s)`, `U_i(s) = D(s)(W_SS(s)^{-1} 1)_i` (i∈S), and `G_j(s) = D(s)[(W_s^{⊗2} p_S)_j − m_S]` (j∉S). Their signs equal the signs of `D`, of `u_i=U_i/D`, and of the off-support slack `g_j=G_j/D` on any interval with `D>0`.

| family | # polys | max degree | reconstruction |
|---|---:|---:|---|
| S21: D, U_i, G_j | 1 + 21 + 28 = 50 (with leading minors below: 70) | D 36; max U 34; max G 36 | 80 modular samples s=100..179 (P=1000000007), rational interpolation/rat_recon, validated on all 80 samples |
| S20: D, U_i, G_j | 1 + 20 + 29 = 50 (with leading minors below: 69) | D 32; max U 32; max G 34 | same |
| leading principal minors of W_SS, S21 | 21 | degrees [0,0,2,4,4,6,8,8,10,14,14,18,16,20,26,26,28,28,30,32,36] | modular determinant + interpolation |
| leading principal minors of W_SS, S20 | 20 | degrees [0,0,2,4,4,6,8,8,10,14,14,18,16,20,26,26,28,28,30,32] | same |

All rational coefficients reconstruct from the one prime and every interpolation was validated at all 80 sample points; saved in `/tmp/w5g2in/polys.pkl`. The D/U/G degree counts agree with `G2_BRANCH_VALIDITY_2026-12-17.md:7-8`. Leading principal minors give Sylvester's criterion for `W_SS(s) ≻ 0` on each leaf; `W_SS ≻ 0` implies the tangent Hessian (on Σv=0) is positive definite, so the strict-second-order leaf condition holds.

### 3.3 The rational covering tree

Root: `[u1, 3/5]`. The tree has 162 leaves (all endpoints rational except the left endpoint `u1`):

- **L0 (endpoint leaf)** `[u1, 111/200]` = `[u1, 0.555]` (S21).
- **B21** = 32 equal rational boxes, i=0..31: `[111/200 + i·17/64000, 111/200 + (i+1)·17/64000]`; these partition `[111/200, 1127/2000]` = `[0.555, 0.5635]` (S21). Width 17/64000 = 0.000265625.
- **SW (switch leaf)** `[1127/2000, 1409/2500]` = `[0.5635, 0.5636]` (both S21 and S20).
- **B20** = 128 equal rational boxes, i=0..127: `[1409/2500 + i·91/320000, 1409/2500 + (i+1)·91/320000]`; these partition `[1409/2500, 3/5]` (S20). Width 91/320000 = 0.000284375.

The top splits form a binary cover: `[u1,3/5]` → `[u1,111/200]`, `[111/200,3/5]`; then `[111/200,3/5]` → `[111/200,1127/2000]`, `[1127/2000,3/5]`; then `[1127/2000,3/5]` → switch and B20. The B21/B20 grids are complete binary midpoint divisions: 63 and 255 total nodes respectively (31 and 127 internal splits; 32 and 128 leaves).

**Leaf predicate (bulk boxes).** For every one of the 70 S21 polynomials (or 69 S20 polynomials): `count_roots(a,b) = 0` and `p((a+b)/2) > 0`, evaluated in exact rational arithmetic (`sympy.Poly.count_roots` over QQ). Then every polynomial is strictly positive on the closed box. The three groups imply `D>0`, all `u_i>0`, all off-support slacks `g_j>0`: for every s in the box, `p(s)` is a strict KKT point of the S-simplex (positive weights, positive slacks) with positive-definite tangent Hessian (from the leading-minor certificates) and value `m_S(s)=1/D(s)`. At the bulk endpoints adjacent to special leaves these conditions approach the boundary values below.

**Replay output** (`/tmp/w5g2in/verify_tree.py`, fresh load of `polys.pkl` + `tree_data.json`):

```text
L21 PASS boxes 32 cover 0.555 0.5635
L20 PASS boxes 128 cover 0.5636 0.6
switch PASS; bad 0 common deg 34
endpoint PASS: root-at-u1 polys 28 otherbad 0 roots total 28
VERIFY TREE PASS
```

### 3.4 Endpoint leaf L0 = [u1, 111/200] and the u1 boundary

`u1 = 1/(2cos(π/7))` is the root in (0.55,0.56) of the exact cubic `m(u) = u^3 − 2u^2 − u + 1`; all remainder tests below use `m`.
On the rational bracket `a = 5549/10000 = 0.5549`, `b = 111/200 = 0.555`:
- 42 of the 70 S21 polynomials (21 leading minors + 21 u-numerators) have `count_roots(a,b)=0` and positive midpoint ⇒ positive on `[a,b]` (hence on `[u1,111/200]`: `W_SS ≻ 0`, all weights > 0).
- exactly 28 polynomials (the S21 off-support slack numerators, all `j ∉ S21`) have `count_roots(a,b)=1`; each vanishes **exactly** at u1 (`rem(p, m)=0`), has sign − at a and + at b, and is positive on `(u1,111/200]`.
- hence on `[u1,111/200]`: `D>0`, all u_i>0, all off-support slacks ≥ 0, with equality only at s=u1. At s=u1 the point is KKT (on-support equations by construction; all 28 outside slacks zero).

At s=u1 itself, `W_{u1}` is PSD: its eigenvalues are `1 + 2u1 cos(2πk/7)`, k=0..6, equal to 0 for k=3,4 and positive otherwise. Since `W_{u1}^{⊗2} p(u1) = (1/D(u1)) 1` (all slacks vanish), for every q∈Δ49:
`q^T W q = p^T W p + (q−p)^T W (q−p) ≥ 1/D(u1)`; so `m_cand(u1) = 1/D(u1) = theta^{-2} = 0.090851972282...` is the global minimum at u1. This is the convex-endpoint argument (same value as W2-CH03 §2.3 / G2_BRANCH_VALIDITY:14).

### 3.5 Switch leaf SW = [1127/2000, 1409/2500] and the support drop

On `[l,h] = [1127/2000,1409/2500]`:
- For S21, all 70 polynomials have no root and positive midpoint **except** `u48`-numerator `u20` (index 20 = state 48): it has exactly one root in `[l,h]`, sign + at l and − at h.
- For S20, all 69 polynomials have no root and positive midpoint **except** the off-support slack `g48`: exactly one root in `[l,h]`, sign − at l and + at h.
- The two exceptional polynomials are the same monic degree-34 polynomial up to sign (`u48.monic() == g48.monic()`; exact polynomial identity). Hence they share the unique root `s* ∈ (l,h)`; the sign changes give `u48>0` on `[l,s*)`, `<0` on `(s*,h]`; `g48<0` on `[l,s*)`, `>0` on `(s*,h]`.

- Therefore S21 is KKT-valid on `[l,s*]` (all u_i≥0, all slacks >0; at s* `u48=0`), and S20 is KKT-valid on `[s*,h]` (all u_i>0, slacks≥0 with `g48(s*)=0`).

**Coincidence at s*.** At `s*`, S21's point has `p_48 = u48/D = 0`, so its restriction to S20 solves the S20 KKT system: `(W_{S20,S20}) p = m 1` and `Σp=1`. Since `W_{S20,S20} ≻0` (leading minors for S20 have no root on `[l,h]` and positive value), the S20 system has a unique solution. Hence the S21 and S20 points and values coincide at `s*`. This is the support-drop boundary: support drops from 21 to 20 there, with equality in the slack `g48=0`; no other weight or slack vanishes anywhere in the window (certified by root counts above). The prior narrower isolating bracket is `[0.5635461759667167, 0.5635461759667169]` (G2_BRANCH_VALIDITY:25-29); the tree uses the wider rational bracket `[0.5635,0.5636]`.

### 3.6 What is certified on [u1,3/5], and what is not

**Session-exact, certified by the tree:** for every s∈[u1,3/5], the recorded two-phase branch point p(s) (S21 for s∈[u1,s*], S20 for s∈[s*,3/5]) satisfies (i) `D(s)>0` and all leading principal minors positive ⇒ `W_SS(s) ≻ 0` and positive-definite tangent Hessian; (ii) all support weights `u_i>0` (with u48=0 exactly at s*); (iii) all off-support slacks `≥0`, positive except at the two exceptional boundaries (`u1`: all 28 S21 slacks zero; `s*`: `g48=0`); (iv) value `m_cand(s)=1/D(s)`. At s=u1 global optimality is proved by PSD of `W_{u1}^{⊗2}`; at s* the two branches coincide. This is a complete rational covering of the s-window for the recorded branch.

**Not certified:** that no other point `p∈Δ49` has a lower value; equivalently `C_s = W_s^{⊗2} − m_cand(s) J_49 ∈ COP_49` is not proved. The tree is not a partition of the KKT cell or simplex: it contains only the recorded branch leaves. Hence W5-08 `N PASS = complete rational covering tree proves G2 all-s` is **NOT met**. No KILL exists (no feasible same-s x/s below m_cand was found; none was searched for here). G2 remains OPEN.

**Relation to prior work.** This extends the W1-TCS-02 local s=3/5 leaf and re-certifies the W1 exact-Sturm branch-validity facts (G2_BRANCH_VALIDITY) in one explicit finite rational box cover: 32 S21 boxes + 128 S20 boxes + endpoint leaf + switch leaf. The endpoint leaf [u1,.555] is stated explicitly (previously residual bookkeeping), and the switch is one exact leaf based on the common polynomial. No new global theorem.

---

## 4. Acceptance ledger against W5-08

| W5-08 edge | outcome |
|---|---|
| I live: some r≤6 optimum ≥ m_cand−1e-8 | **not met** (r=1 exactly K2*; r=2..6 not run) |
| I kill: all r≤6 optimum ≤ K2*+1e-7=0.093122281 | **not met** (only r=1; no r=2..6 value) |
| undefined → record definition obstruction | **recorded** (§2.1, §2.4) |
| N PASS: complete rational covering tree proves G2 all-s | **not met** (branch-validity cover only; G2 global open) |
| N KILL: feasible x/s below m_cand | **none found**, no kill |

No corridor claim and no admission. G2 remains OPEN; L-CONIC-1 and the rest of WAVE4's statuses are unchanged.

---

## 5. Reproduction (wick CPU)

All scripts/data are in `/tmp/w5g2in/` on wick. Sequence (PYTHONDONTWRITEBYTECODE=1 optional):

```text
ssh wick 'cd /tmp/w5g2in && /home/callard/shannon/.venv/bin/python -B recon.py'    # D,U,G polynomials -> polys.pkl
ssh wick 'cd /tmp/w5g2in && /home/callard/shannon/.venv/bin/python -B recon2.py'   # leading minors -> polys.pkl
ssh wick 'cd /tmp/w5g2in && /home/callard/shannon/.venv/bin/python -B tree_build.py'  # tree_data.json; prints leaf counts
ssh wick 'cd /tmp/w5g2in && /home/callard/shannon/.venv/bin/python -B verify_tree.py'  # independent replay: VERIFY TREE PASS
```

Core files: `recon.py` / `recon2.py` (modular sampling, rational reconstruction; mod P=1000000007, 80 samples), `sturm_basic.py` (whole-box Sturm screen), `sturm_survey.py` (local survey of switch/endpoint brackets), `tree_build.py` (builds the 32+128 rational boxes and special leaves), `verify_tree.py` (fresh exact replay), `tree_data.json` / `polys.pkl` (data).

Key arithmetic: `count_roots(a,b)` returns 0 on every bulk leaf for all its 70/69 polynomials, with positive midpoint; endpoint counts: 28 one-root polynomials (all = u1) + 42 zero-root polynomials; switch: S21 exactly `u20` one root (+ at l, − at h); S20 exactly `g48` one root (− at l, + at h); `u20.monic() == g48.monic()`, degree 34.

---

## 6. Backlinks, calibration, delivery

**Exact backlinks (substring-checked).**

- W5-08: `WAVE4_INTEGRATION.md:309` — *“Define admissible type-I cone E_s and run r=1..6; extend the s=3/5 rational leaf to rational boxes over s in [u1,3/5]”*; same task in `WAVE3_INTEGRATION.md:298` (W4-04).
- O-G2 / O-CH01-I/N: `WAVE4_INTEGRATION.md:275` — *“Prove `A_s = W_s^{tensor2} - m_cand(s) J_49 in COP_49` for `s in [u1,3/5]`”*; `:278` — *“Define genuine type-I cone `E_s`; define type-N rational boxes and build exact covering tree over `s in [u1,3/5]`.”*
- W1-SPEC-01: `WAVE1/W1_SPEC.md:92` — *“For every s∈[555/1000, 3/5] there exist r≤6, a symmetric 49×49 matrix E_s of rank ≤r, and an element S_s of the degree-8 Parrilo/SOS cone K2 such that”*; `:96` kill test KT-SPEC-02.
- W2-CH01: `WAVE2/W2-CH01.md:123` — *“Natural convex reading is vacuous.”*; `:124` — *“Genuine indefinite copositive `E` ... makes the augmented problem bilinear/nonconvex; no SDP formulation or algorithm is recorded”*; `:126` — *“the I branch remains UNTESTED and unformalised.”*; `:130` — *“Only the TCS-02 local leaf is verified (exactly, §2)”* (N branch).
- W1-TCS-02: `WAVE1/W1_TCS.md:130-138` — *“Claim (CONJECTURE): there exists a finite rational box partition of the semialgebraic KKT cell ...”*; `:138` — *“Hence p* is a strict KKT local minimizer with strict complementarity and positive second variation at s=3/5, and by continuity a rational neighbourhood of that point is locally certified.”*
- Branch/switch facts: `research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:14-29` — S21/S20 Sturm positivity and `s*` isolation; `:25` — *“u48 has exactly one root in [0.5635,0.5636]”*; `:26-29` — *“Exact Sturm positivity on [0.555, l] for S21 ... [h, 0.60] for S20”*.

**Calibration.** C5, G27, vacuity, G0, A38-3: N/A — this is a C7-specific finite n=2 gate report with no all-n/multiplicative claim. No evidence is promoted; all new exact items are session-exact (not independently graded).

**Ledger-draft (for CRO/PMO intake only; no ledger edit):**
- `W5-G2IN-N`: session-exact rational box tree certifies the recorded S21/S20 KKT branch (weights/slacks signs, positive tangent Hessian, two exact boundary leaves) on `[u1,3/5]`; status `EXACT-BRANCH-VALIDITY (author-exact; pending grader)`, local only, not G2.
- `W5-G2IN-I`: type-I original predicate undefined; chosen literal rank-r reading r=1 = K2* (vacuous) and r=2..6 nonconvex/unrun; status `DEFINITION OBSTRUCTION`; no live/kill claim.

*End of W5_G2IN.md — task-50 / w5-g2in, tree-bba8c42c2ad1a828. No commit.*
