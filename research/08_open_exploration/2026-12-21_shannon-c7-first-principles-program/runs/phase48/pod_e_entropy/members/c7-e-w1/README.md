# c7-e-w1 — Phase 48: C1 343-coset exact evaluator verified; vertex/two-coset/sparse scan, full SLSQP/PG not completed

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 48 (`task-212`) |
| Target | Locate/derive exact343-coset q evaluator & C1 plane; verify uniform crystal Rphi `.429682791149`; implement projected-gradient/SLSQP over q∈Δ343; multi-start on C1; seek below `.429682791149` or≤0; report best q/support/coverage/timing |
| Status | **Evaluator located/adapted and baseline verified exactly; no q below `.429682791149` found in completed scans. Full dense-q SLSQP/projected-gradient NOT completed (dense q eval takes ~41.6 s; no PG/SLSQP iterates).** All343 vertices: min Rphi `.429682791149` at q=δ0 (max `.878541324715`); 1026 two-coset mixtures: best Rphi `1.014009722437`; 20 random sparse Dirichlet q (supports3/5/10/20): min Rphi `1.396425`; dense uniform q (1/343 all): Rphi `6.659396`, R2 `6.332395` wall41.6s. Baseline q=δ0 R2 `.261451487651482`, Rphi `.429682791149131`, RJ `.202629573137674`, Rfull `−.0471444425205567`, H−L `.882103906111356`. No drop/≤0; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase47.md](README_phase47.md), [README_phase46.md](README_phase46.md).
Natural logs. **Convention: crystal uniform on H=K⊥ is q=δ0 (not q=uniform on343 cosets).**

---

## 0. Outcome in one screen

1. **C1 plane and exact343-coset evaluator:**
   - C1 n9 Rphi-best plane K rows:
     `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`
     (rank3; H=K⊥ size7^6=117649; quotient `Kx∈F7^3`, 343 cosets).
   - Evaluator derived from prior Phase31 `quotient_trie.py` (old n9 best-R2
     plane) and adapted to C1 in `scripts/c1_coset.py`:
     `p_q(x)=q(Kx)/|H|`, `q∈Δ343`; D9=`{0,±1}^9`, offsets weights
     `W_d=u^{wt(d)}`; for x in coset t conditional weights
     `q(t+Kd)W_d/Z`. For C1, `Wsum_s=Σ_{d:Kd=s}W_d` is **constant**
     `Z=2.415977352615861` for all343 syndromes (verified min≈max), so row
     denominator is q-independent Z. Exact trie DP per active coset t
     averaged with weight q[t] gives EC, E[−lnC], EH, Eφ, Ea, Cfull;
     R2,Rphi,RJ,Rfull,H−L.
   - `q=δ0` baseline reproduces n9Rphimin crystal exactly:
     **R2 `.261451487651482`**, **Rphi `.429682791149131`**,
     RJ `.202629573137674`, Rfull `−.047144442520557`,
     H−L `.882103906111356`, Ea `2.901287858253706`,
     target `1.708459928276`, Cfull `.189889019427542`, D0 size41,
     wall `.0008 s`.
2. **All343 vertices q=δ_s** (wall `.33 s`):
   - Rphi min **`.429682791149131`** at s=0 (best); max `.878541324715`.
   - R2 min `.261451487651482`, max `.752185995932209`.
   - So δ0 is the best vertex; affine coset s≠0 gives higher values.
3. **Two-coset mixtures from δ0:** `q=(1−t)δ0+tδ_g` for all342 g≠0 and
   `t∈{.25,.5,.75}` — **1026 exact evaluations**, wall `3.47 s`.
   - Best Rphi **`1.01400972243684`** at g=245,t=.25 (R2 `.728661271723`);
     all are worse than baseline `.429682791149`.
4. **Random sparse Dirichlet q:** supports k=3,5,10,20 (5 starts each,
   seed4801), 20 exact evaluations, wall included in scan total `5.44 s`.
   - Min Rphi **`1.396425`** (k=3), min R2 `1.091594`; all worse than
     baseline.
5. **Dense uniform q=(1/343,...,1/343):** Rphi **`6.659396019728469`**,
   R2 `6.332394697064578`, wall **`41.6 s`** for one exact evaluation
   (active343; this is uniform on allF7^9, not the crystal).
6. **Projected-gradient/SLSQP status:** full dense-q projected-gradient or
   SLSQP was **not completed**: exact dense q evaluation costs ~`41.6 s`,
   so finite-difference 343-dimensional gradients are impractical in the
   available time; no PG/SLSQP iterates/KKT diagnostics were produced.
   Completed exact scans (all vertices, all two-coset mixtures at three
   weights, random sparse supports) found **no Rphi below baseline or ≤0**
   and no R2≤0 among these q. This is honest partial coverage of q∈Δ343;
   no global minimum claim over full simplex; no proof; no unconditional
   Theta claim.

---

## 1. Formula / artifacts

```
p_q(x)=q(Kx)/7^6, q∈Δ343
D9={d∈{0,±1}^9}, W_d=u^wt(d), Z=Σ_{d:Kd=s} W_d=2.415977352615861 ∀s
row(t) weights q(t+Kd)W_d/Z; average over t with q[t]
R2=Σ_i E[−ln C_i]−target, Rphi=Σ_i E[φ(C_i)]−target,
target=Ea ln(1/u), Cfull=E[Σ rowweights²],
RJ=Σ−ln E[C_i]−target, Rfull=−ln Cfull−target, H−L=ΣE[H_i]−target.
```
Artifacts:
- `scripts/c1_coset.py` (exact coset evaluator, baseline + uniform dense check),
- `outputs/sparse_q_scan.json` (baseline, all343 vertices ranges, all1026
  two-coset rows, 20 random sparse q rows, dense uniform baseline, timings).
- Uses copied `phi_collision.py`, `entropy_lib.py`.
No pycache/network/installs/git; writes only this member directory.

---

## 2. Handoff to lead

- C1 plane rows verified; exact343-coset evaluator adapted from Phase31
  quotient_trie; Wsum constant Z=2.415977352615861.
- **q=δ0 baseline exact:** R2 `.261451487651482`, **Rphi `.429682791149131`**,
  RJ `.202629573137674`, Rfull `−.047144442520557`, H−L `.882103906111356`,
  D0=41. Note q=uniform (all343) is not crystal: Rphi6.659396/R2 6.332395
  wall41.6s.
- Completed exact scans: all343 vertices min Rphi baseline at δ0,max
  `.878541`; 1026 two-coset mixtures best Rphi `1.014009722437`;20 random
  sparse Dirichlet min Rphi `1.396425`. No Rphi below `.429682791149`, no
  Rphi≤0, no R2≤0 in these q.
- **Not done:** full dense projected-gradient/SLSQP (dense eval ~41.6s;
  no iterates/KKT); no global simplex minimum proof; no below-baseline
  counterexample. No unconditional Theta claim; corridor unchanged.
