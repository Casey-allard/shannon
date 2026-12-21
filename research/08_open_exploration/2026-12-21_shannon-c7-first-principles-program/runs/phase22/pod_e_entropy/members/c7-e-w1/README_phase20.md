# c7-e-w1 — Phase 20: finite-DAG Bellman potential LP and corrected n6 mixture

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 20 (`task-129`) |
| Target | Finite prefix-tree Bellman potentials for operators A (C-collisions) and B (path probabilities); LP min root, terminal V≥1, slack, nonconstant V; c_H=.02708374; verify nonproduct n6 mixture |
| Status | **LP minimum root exactly equals backward harmonic potential `Eproduct/D = exp(−R+n c)`**. At corrected `c=c_H=.02708374` all tested n=1/2/3 candidates have root≤1; H u1 and H×H n6 saturate at exactly1. Nonproduct n6 mixture corrected: `C_full=.199885639488`, `R_full=.403201620267`, `R_full/6=.0672002700>c_H`; **Phase-19 c_cap=.01914983 is RETRACTED**. H remains tightest per-coordinate at c_H. No uniform proof; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior reports: [README_phase19.md](README_phase19.md),
[README_phase18.md](README_phase18.md), [README_phase17.md](README_phase17.md).
Natural logs. `C_j=Σq_j²`; `k=min(3,n)` for n≤3; six-coordinate tests use two
3-blocks. `c_H=0.0812512110886527/3=0.02708373702955` (exact H R_full/3; brief
`.02708374` rounded; using rounded c gives H root `1.000000009` only by
rounding). `D=exp(−kΛln(1/s)−k c_H)`. Operators:
`T_A V(u)=E[∏_{j=1}^k C_{i+j} V(u_{i+k})|u]`,
`T_B V(u)=E[∏_{j=1}^k q_{i+j}(Y_{i+j}) V(u_{i+k})|u]`.
Root is an artificial empty prefix before X; terminal leaves at full y paths.

---

## 0. Outcome in one screen

1. **LP implemented and solved exactly on n=1,2,3 candidates.**
   Variables `V(root)` and `V(leaf)` for every positive-probability full path
   leaf; constraints
   `V(root) - D^{-1} Σ_leaf w_leaf V(leaf) >= 0`,
   `V(leaf) >= 1`; minimize `V(root)`. Here `w_leaf` is the path weight under
   operator A (q-joint·∏C) or B (path-probability product: `p_x K_x(y)^2`).
   The LP optimum is exactly `V(root)_min = Σw_leaf/D = Eproduct/D`; leaves
   `V(leaf)=1`, root slack `=0` to `≤2.2e-15`. **LP min root equals the exact
   backward harmonic potential**; LP is not an independent shortcut unless V is
   restricted.
2. **Root values at `c_H=.0270837370`** (`root_A`, `root_B`; all ≤1 except none
   >1; H exact1):

   | candidate | n | leaves | `D` | `R_rep` | `R_full` | **root_A** | **root_B** |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | p1 | 1 | 11 | .847941 | .20499990 | .20499990 | .837013 | .837013 |
   | p1² | 2 | 121 | .719004 | .40999981 | .40999981 | .700590 | .700590 |
   | p2 | 2 | 77 | .753756 | .25355816 | .26091468 | .819230 | .813225 |
   | n2 S20 | 2 | 68 | .812762 | .20374654 | .21028498 | .861070 | .855459 |
   | p1³ | 3 | 1331 | .609673 | .61499971 | .61499971 | .586403 | .586403 |
   | p1⊗p2 | 3 | 847 | .639141 | .45855807 | .46591458 | .685706 | .680680 |
   | **H u1** | 3 | 147 | .587847 | .08125121 | .08125121 | **1.000000** | **1.000000** |
   | H s=.6 | 3 | 147 | .580676 | .16662106 | .16662106 | .918173 | .918173 |
   | uniform n3 | 3 | 9261 | .364015 | 2.11079823 | 2.11079823 | .131395 | .131395 |
   | S62 | 3 | 216 | .712433 | .23303594 | .24157123 | .859173 | .851871 |
   | S65 | 3 | 257 | .704872 | .25151389 | .25948500 | .843443 | .836747 |
   | p* | 3 | 509 | .755866 | .22822529 | .23834819 | .863316 | .854621 |

   Root formula check: `root_A=exp(−R_rep+n c_H)`,
   `root_B=exp(−R_full+n c_H)`. For H both exactly1; all other n123 roots<1.
3. **Nonconstant V stats / slack (n≤3):** for every row except H u1 the LP
   optimal potential has `V(root)=root<1`, all leaves `V(leaf)=1`; hence
   nonconstant with min=`root`, max=1, mean≈1, leaf count as table. For H u1
   `V(root)=1,V(leaves)=1`: constant `V≡1`, nonconstant=false. Root constraint
   slack in `bellman_lp.json`: `|slack|≤2.2e-15`; terminal slack `V_leaf−1=0`.
   LP min root matches harmonic root to `≤6e-15` on all rows.
4. **n=6 H×H and nonproduct mixture (full exact leaf enumeration):**

   | point | leaves | E[Z] | C_full | R_rep | R_full | root_A(c_H) | root_B(c_H) |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | H×H | 21609 | .3455643103 | .3455643103 | .1625024222 | .1625024222 | **1.000000** | **1.000000** |
   | mixture `0.8H×H+0.2H2×H2` | 112945 | .1810153742 | **.1998856395** | **.5023650529** | **.4032016203** | **.711868** | **.786078** |

   For the mixture `target=1.206808258269`, `Λ=.341564751681`;
   `R_full=.403201620267`, **`R_full/6=.067200270044`**. All roots at c_H are
   `<1` (mixture root_B=.786078<1); H/H×H root=1. No lower R_full/n point was
   found; H `.0270837370` remains the minimum known per-coordinate R_full.
5. **Correction to Phase 19:** the reported mixture `R_full=.11489899` and
   `c_cap=.0191498317` came from double-counting `p_y`; **retracted**. Correct
   values above are larger `R_full=.4032016203`, `c=R_full/6=.06720027>c_H`.
   Therefore only `c_H=.02708374` is used; no cap below c_H. (The old c_cap
   values in copied Phase-19 artifacts are superseded by this README/output.)
6. **All tested candidates pass at c_H:** root_A/root_B≤1, with H u1 and H×H
   exactly saturating 1. The finite DAG LP cannot prove a uniform gap by itself:
   its minimum root is the harmonic expectation ratio `Eproduct/D`, which is
   ≤1 exactly when `R_full≥n c_H` (or R_rep); nonconstant V exists trivially as
   back-propagated value. The missing all-n proof remains a uniform lower bound
   on R_full/R_rep (or a genuinely restricted potential).

---

## 1. LP formulation and equivalence check

For one block of `k` coordinates, root→leaves:
```
min V(root)
s.t. V(root) - (1/D) Σ_l w_l V(leaf_l) >= 0
     V(leaf_l) >= 1  for every reachable full path leaf l.
```
Operator A weights: `w_l = p_x ∏_j q_j(y_j) · ∏_j C_j(prefix_j)`
(`Σw= E_q[∏C_j]=E Z`).
Operator B weights: `w_l = p_x ∏_j q_j(y_j)^2 = p_x K_x(y)^2`
(`Σw= C_full = Σ_x p_x Σ_y K_x(y)^2 = m^{-2}Σ_{x,y}p_xp_y²W_xy²`).
At optimum all `V(leaf)=1` (increasing leaves only tightens root), so
`V(root)_min=Σw/D`. Here `D=exp(−kΛln(1/s)−k c_H)`; for full n=1,2,3
`k=n`; for n6 two blocks, root=`Eproduct/D^2=exp(−R+6c_H)`.
The equality with backward harmonic potential is exact: define
`V(u)=E[future product|u]/D^{#remaining blocks}`; then `TV=D V` and terminal
`V=1`; root = `Eproduct/D^{blocks}`. We numerically solved the LP with HiGHS
for every n≤3 candidate and reproduced the harmonic root to `≤6e-15`.
For n6, exact filtered tree leaves (21,609 for H×H; 112,945 for mixture) give
the roots in the table; full 6-step recursion (not a matrix) was used.

For n≤3, `V(root)` and `V(leaf)` are stored in `outputs/bellman_lp.json`
(`LP_A`/`LP_B` stats: min_root,V_root,V_leaf_min/max/mean,harmonic_root,diff,
root_slack,nonconstant). All leaves equal1; root as table.

---

## 2. Corrected nonproduct mixture verification

Construction: `p=0.8·uniform(H×H)+0.2·uniform(H2×H2)`, with
`H={x:x0+2x1+3x2=0}`, `H2={x:x0+2x1+4x2=0}` (both n3 u1 global hyperplanes),
indexed as 6 coordinates in two 3-blocks. Direct exact leaf enumeration:
`EZ=.181015374163209`, `C_full=.199885639487907`, `Λ=.341564751681493`,
`target=1.20680825826903`; hence
`R_rep=.502365052926262`, `R_full=.403201620266963`,
`R_full/6=.0672002700444938`. The old Phase-19 `.114898988`/`.0191498317`
values are **wrong (double-counted p_y)**; all c_cap statements using them are
void. At `c_H`, root_A=.711868104835, root_B=.786078044607 (<1).
H×H: `EZ=C_full=.345564310301`, `R_rep=R_full=.162502422177`, roots1 at c_H.
H u1 n3: `EZ=C_full=.587847182779`, R=.081251211089, D=.587847182779=root1.

No R_full/n below c_H was found: known ratios:
H/H×H `.02708374`; Hdef `.05554`; mixture `.06720`; p* `.07945`;
S62 `.08052`; S65 `.08650`; n2 S20 `.10514`; p2 `.13046`; p1 `.20500`;
uniform `.70360`. H remains tightest per-coordinate at c_H.

---

## 3. Status / missing lemma

**Proved/verified:**
- finite DAG LP minimum root equals exact backward harmonic potential
  `Eproduct/D`; terminal leaves1, root slack0; nonconstant V given for every
  candidate except H (constant V≡1); H×H also root1;
- corrected mixture numbers above; c_cap retracted; all tested root≤1 at c_H;
- no positive-probability cycle/path violating R_full/R_rep; no lower c point.
- `R_full` remains valid lower bound on `H−L`; at c_H, root_B≤1 equivalent to
  `R_full≥n c_H`.

**Missing uniform lemma:** a proof that `R_full≥n c_H` (or R_rep/R2/Rphi
≥c n) for all window global minimizers. A per-point Bellman potential is
equivalent to this averaged inequality; arbitrary V LP is not independent
without a structural restriction. No uniform proof, no counterexample; no
unconditional Theta claim; EOH out of scope.

---

## 4. Reproduction

From `runs/phase20/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-20 script:
- `bellman_lp.py` -> `outputs/bellman_lp.json`
Copied Phase-0..19 scripts/outputs remain; no pycache/network/installs/git;
writes only this member directory.

---

## 5. Handoff to lead

- Corrected Phase-19 mixture: `C_full=.199885639488`, `R_full=.403201620267`,
  `R_full/6=.06720027>c_H`; retract c_cap=.01914983. H still tightest
  per-coordinate at c_H=.02708374.
- LP n1/n2/n3 roots: all ≤1 at c_H; H=1.000000; other roots .131395–.918173;
  LP min root equals harmonic `exp(−R+n c_H)` to ≤6e-15; nonconstant V with
  root<1/leaves1 for all except H constant1; slack ≤2.2e-15.
- n6: H×H root_A=root_B=1 exactly; mixture root_A=.711868, root_B=.786078
  (<1), leaves112945; no lower R_full/n than H.
- Finite-DAG LP equivalence means no free potential shortcut; missing uniform
  R_full/R_rep lower bound remains; no unconditional Theta claim.
