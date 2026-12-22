# c7-e-w3 — Phase 44: tensor-factorization theory, flattening/MI criterion, semigroup additivity, KKT obstruction

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-200`) |
| Phase-44 target | theory direct sum `K⊥=K1⊥×K2⊥`/product `p=p1⊗p2`; flattening rank1/MI0 criterion; tensor additivity R2/Rphi/RJ/Rfull/H−L; semigroup predictions; KKT/block-factorization proof attempt whether optimality forces product; no overclaim |
| Status | `partial` — theory/identity checks completed. Direct-sum uniform `p` is literal tensor product across the block cut; flattening rank1 iff product across cut; MI0 iff product across that cut (all cuts needed for full product). Tensor additivity of R2/Rphi/RJ/Rfull/H−L holds for contiguous ordered product. Semigroup arithmetic matches known minima: `2a=.04391086445` (n12), `a+b=.028246190992` (n15), `2b=.012581517534` (n18), `2a+b=.050201623218` (n21); Rphi predictions `2a=.65484410039, a+b=.843853625, 2b=1.032863149578, 2a+b=1.171275675` match known product values. Small tests verify `p1⊗p2` and `p1^3` flattening rank1/MI0; `H n3` nonproduct has rank7/MI=ln7=1.94591. **No proof optimality forces product**: n9best shear is non-product/indecomposable and is the lowest tested R2; KKT of nonlinear R2/Rphi does not decouple; non-product equal/lower candidates not excluded. No new large-n flattening or LP search in this theory member (w1/w2/w4); no overclaim. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Direct sums, flattening rank and MI (`scripts/01_factorization_theory.py` → `outputs/01_factorization_theory.json`)

- `K=K1⊕K2` on coordinate blocks `n1,n2` ⇒ `K⊥=K1⊥×K2⊥`; uniform `p=uniform K⊥=p1⊗p2`; support is rectangle; density flattening `M` reshape `7^{n1}×7^{n2}` has **rank1**, singular values only one positive; `MI=H(p1)+H(p2)−H(p)=0`; product residual zero.
- Conversely, classical `p` with flattening rank1 across cut trivially factorizes `p=p1⊗p2`; `MI=0` iff independent across cut. **One cut MI0/rank1 does not imply full coordinate product**; must check all relevant cuts/factorizations. For uniform `K⊥`, full product iff support rectangle at every cut; non-block crystals have higher rank/MI.
- Small examples computed: `p1⊗p2` n3 split1|2 rank1, MI≈−8.9e−16, support rectangle, support105; `p1^3` split1|2 and2|1 rank1, MI0, support125; `H n3` uniform hyperplane split1|2 and2|1 **rank7**, MI=`ln7=1.945910149`, support not rectangle, support49 ⇒ non-product. (So pairwise-uniform/marginal checks are insufficient; use actual flattening rank/MI.)
- For a literal product minimizer: n12 `p6⊗p6` should be rank1 at6+6; n15 `p6⊗p9` rank1 at6+9; n18 `p9⊗p9` rank1 at9+9; n21 `p6⊗p6⊗p9` rank1 at contiguous6+15 or9+12 cuts. Large-n SVD/MI verification is w1/w2/w4 (w3 only theory/small examples); no claim those matrices were recomputed here.

---

## 2. Tensor additivity and semigroup predictions

For contiguous blocks and product `p=p1⊗p2`, the sequential conditional collision sequence concatenates; hence
`R2=ΣE[−lnC_i]−target`, `Rphi=ΣEφ(C_i)−target`, `RJ=Σ−ln(EC_i)−target`, `Rfull=−lnC_full−target` are additive; `C_full(p1⊗p2)=C_full(p1)C_full(p2)`; `target=E[a]ln1/u` additive; `H(p)=H(p1)+H(p2)`; `H−L` additive. Only `H` and full-row `C_full` are order-invariant; R2/Rphi/RJ sequential values depend on coordinate order, so semigroup prediction assumes block-contiguous order (order optimization can lower, e.g. n12).

Set `a=.021955432225` = n6 R2-min orbit (Rphi `.327422050195`; different from n6 Rphi-min `.296847404346`), `b=.006290758767` = n9best (Rphi `.516431574789`). Tensor predictions vs known minima:

| n | semigroup | predicted R2 | known best R2 | predicted Rphi | known Rphi |
|---:|---|---:|---:|---:|---:|
|12|`2a`|.04391086445|.043910864451|.65484410039|.654844100|
|15|`a+b`|.028246190992|.028246190993|.843853625|.843853625|
|18|`2b`|.012581517534|.012581517534|1.032863149578|1.032863149578|
|21|`2a+b`|.050201623218|.050201623218|1.171275675|1.171275675|

All match to rounding; known n12/n15/n18/n21 R2 minima are consistent with literal products of the n6 R2-min orbit and n9best. (n12 best R2 value equals `2a`, not `2×K*`; label/ordering should use the n6 R2-min orbit.) No new rows/densities were reconstructed in this theory member; w1/w2 verify literal rank1.

---

## 3. KKT/block-factorization: does optimality force product?

- **No proof.** The face `W^{⊗n}p=θ^{-n}1,p≥0` is linear and invariant under tensor decompositions, but contains many **non-product** feasible points: n9best shear rows share a line/are sheared (dim3 indecomposable, not `K6⊕line` direct sum), `H n3` uniform hyperplane is non-product (rank7/MI ln7), and generic LP vertices are non-product.
- n9best (`R2=.00629`, lowest tested across n6/n9/n12/n15/n18/n21) is **non-product**, proving optimality (at least local/tested) does not force literal product; global optimality/product-rigidity is open. At n12/n15/n18/n21 the best known values happen to equal tensor-additive products, but no proof excludes a non-product crystal/state with equal or lower R2/Rphi.
- KKT/stationarity for minimizing nonlinear R2/Rphi over P_n involves derivatives through all prefix conditionals/collisions and target; these do not decouple into block equations unless `p` is assumed product. No block-factorization/rigidity theorem; R2/Rphi are not convex, and mixtures/interior states could in principle equal/lower (tested n9 mixtures raised values, but not a proof). Missing: an entropy/KKT inequality forcing a product decomposition at a minimizer.
- No obstruction theorem to non-product improvement found; no new counterexample here; no overclaim; no invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase44/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_factorization_theory.py` → `outputs/01_factorization_theory.json`, `outputs/01_run.log` | semigroup arithmetic/table, tensor-additivity/factorization/KKT theory, small flattening/MI examples (`p1⊗p2`, `p1^3`, `H n3`) |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase29/30/34/37/43 results/synthesis, phase44 brief, phase0 n2 minimizers. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Direct sum ⇒ uniform product; flattening rank1 iff product across cut; MI=0 iff independent across cut; one cut insufficient for full product | classical proof + small numeric | §1; JSON |
| Tensor additivity R2/Rphi/RJ/Rfull/H−L for contiguous ordered product; semigroup predictions 2a,a+b,2b,2a+b match n12/15/18/21 R2 and Rphi known minima | identity+arithmetic | §2; JSON |
| Small examples: p1⊗p2 and p1^3 rank1/MI0; H n3 rank7/MI ln7 nonproduct | numeric | §1; JSON |
| No KKT/product-rigidity proof; n9best non-product lowest R2; non-product equal/lower candidates not excluded; no obstruction theorem | theory/open | §3 |
| Large-n literal flattening ranks/MI and search for non-product equal/lower candidates | **OPEN**, w1/w2/w4 | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
