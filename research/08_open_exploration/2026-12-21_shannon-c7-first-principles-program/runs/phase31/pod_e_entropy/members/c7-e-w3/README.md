# c7-e-w3 — Phase 31: H-periodic coset family `p_q` on n9 best-R2 `K`; quotient reduction, vertices, mixtures and obstruction

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-161`) |
| Phase-31 target | prove `p_q∈P9` via Fourier support K; derive/verify quotient trie; symmetry classes of g∈G/H≅F7³; mixture behavior/convexity; pairwise/full-simplex minima; obstruction |
| Status | `partial` — **Fourier proof established** for all q on Δ343: `p_q(x)=q(Kx)/|H|` has Fourier support `K`; K hitting kills all nonzero modes; `W^{⊗9}p_q=θ^{-9}1`; every `p_q∈P9` exact u1 face minimizer. **Correct quotient reduction derived**: all343 syndrome weights `W(t)=Σ_{Kd=t}W_d` are equal `Z0=2.415977352616=|H|θ^{-9}` (offset counts 39–65), but the **row law at X-syndrome s is `q(s+Kd)W_d/Z0`**, and X has syndrome distribution `q(s)`. **The single trie with leaf weights `q(Kd)W_d/Z0` is valid only at s=0 (or q uniform), not for general q**; correct evaluation averages each s-trie weighted by q(s). All343 vertices `q=δ_s` are translates and have identical baseline `R2=.006290758767`, `Rφ=.516431575`, `R_J=−.020822570`, `R_full=.003175785`. Uniform q gives uniform F7^9, `R2=Rφ=9·.70359941=6.3323947`, far above vertices. No concavity/analytic optimum proved; no analytic obstruction to R2≤0; no negative found in this theory work. Pairwise/full scans are w2/w4; no overclaim. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Setup and Fourier proof (`scripts/01_quotient_theory.py` → `outputs/01_quotient_theory.json`)

Best n9 plane `K=rowspan(R)` with rows `(4,5,0,2,5,1,1,0,0)`, `(5,3,4,5,5,6,6,1,1)`, `(0,0,0,0,0,0,1,2,3)`; `H=K^⊥`, `|H|=7^6=117,649`, quotient `G/H≅F7^3` size343, syndrome `s=Kx`.

For `q∈Δ343`, define `p_q(x)=q(Kx)/|H|`. For `k∉K`, the character `x↦ω^{-k·x}` is nontrivial on H (since `k∉(K^⊥)^⊥=K`), so its sum over each coset vanishes; hence `supp p̂_q⊂K`. Every nonzero `k∈K` hits `{3,4}`, so the `W^{⊗9}` eigenvalue `∏λ_{k_i}=0`; the constant mode gives `W^{⊗9}p_q=θ^{-9}1`. Therefore **`p_q∈P9`** (all vertices KKT equality, energy `θ^{-9}`) for every q, an exact u1 face minimizer. `|H|θ^{-9}=Z0` below.

---

## 2. Correct quotient/trie reduction

Compatible offsets are `d∈box={0,±1}^9` (`3^9=19,683`), with syndrome `t=Kd∈F7³` and weight `W_d=u1^{wt(d)}`. For fixed syndrome `t`, the total weight
`W(t)=Σ_{d:Kd=t}W_d`
is **constant over all343 t**:
`W(t)=Z0=2.41597735261586=7^6θ^{-9}`, while the number of offsets per syndrome varies from **39 to65** (syndrome0 has39 offsets; these are the `D=K⊥∩box` offsets used in the uniform-H trie). `Σ_tW(t)=343Z0=(1+2u1)^9=828.680231947`.

The row distribution at `X=x` with syndrome `s=Kx` is
`P(Y=x+d | X=x, syndrome s)= q(s+Kd) W_d / Z0`
(not `q(Kd)W_d/Z0` in general; `Z0` is constant so normalization is automatic). X itself has syndrome distribution `q(s)`. Therefore the exact expectation is
```
E[F(C_i)] = Σ_{s∈F7³} q(s) · E_{offsets d, weights q(s+Kd)W_d/Z0}[F(C_i)],
target = Σ_s q(s) · [Σ_d q(s+Kd)W_d wt(d)/Z0] ln(1/u1),
R2=Σ_i E[−ln C_i]−target,  Rφ=Σ_i Eφ(C_i)−target.
```
The brief's single-trie formula with leaf weights `q(Kd)W_d/Z0` is the `s=0` row law only; it coincides with the full expectation at vertices `q=δ_0`, for uniform `q`, and for translation-invariant q, but **not for a general mixture**. Any proper scan of q mixtures must average over X syndromes (for pairwise mixtures only s=0 and s=g contribute). This is the main quotient-reduction correction/audit point.

---

## 3. Vertices, endpoints, uniform q, symmetry

- **Vertices `q=δ_s`:** `p=uniform(coset s+H)`, all343 are translations of H; W is translation-invariant, so all vertices have the same values as uniform H: `R2=.006290758767`, `Rφ=.516431575`, `R_J=−.020822570`, `R_full=.003175785`, `E[a]=2.801243956`, `D=39`, `H−L=.882103906111`. Verified at s=0 by trie reproduction (`.0062907587671/.5164315747890`).
- **Uniform q=1/343:** `p_q` is uniform on F7^9; `R2=Rφ=9·.70359941=6.3323947`, much larger than vertex values. So the simplex center is not a minimizer.
- **Pairwise mixture:** with `q=(1−t)δ_0+tδ_g`, X has syndrome0 with prob `1−t` and syndrome g with prob t. Row at s=0 is `(1−t)μ_0+tμ_g`; row at s=g is `tμ_0+(1−t)μ_{−g}`, where `μ_s(d)=W_d1_{Kd=s}/Z0` are the conditional offset laws. Thus the mixture value is a **weighted average of two nonlinear trie functionals**, not one trie of `q(Kd)`; both must be evaluated and combined. Translation `g→−g` maps the unordered pair to itself with `t→1−t`; hence 342 nonzero g fall into **171 unordered pairs** modulo ±. Additional coordinate-automorphism classes of K may merge directions, not computed here.
- **Concavity:** no concavity/convexity theorem for `t↦R2/Rφ` along these mixtures was proved; `R2/Rφ` involve ratios/logs of rational functions of q, and vertices are all tied, so endpoint convexity alone would not exclude interior dips. Pairwise+full-simplex scans (w2/w4) are required; no negative point is produced by this theory script.

---

## 4. Obstruction/status and no-overclaim

- No analytic obstruction to `R2≤0` on Δ343; vertex R2 margin is tiny `.00629`, Rφ robust `.42968`. Pairwise/full-simplex minima unknown in this member; no claim that mixtures cannot beat vertices.
- `R_J`/`R_full` positivity already refuted at n6/n9; only R2/Rφ live. Any R2∩≤0 would kill only R2; Rφ≤0 would kill the strongest bound; neither found here.
- `p_q∈P9` and exact quotient law are proved; correct averaging over X syndromes is mandatory. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase31/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_quotient_theory.py` → `outputs/01_quotient_theory.json`, `outputs/01_run.log` | Fourier/quotient theory; enumeration of box syndromes/weights (all343 equal Z0, counts39–65); vertex baseline trie; correct mixture formulas/symmetry |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase28–30 results/synthesis, phase31 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| `p_q(x)=q(Kx)/|H|` has Fourier support K; K hitting ⇒ `W^{⊗9}p_q=θ^{-9}1`; all q∈Δ343 give exact P9 u1 face minimizers | proof | §1 |
| Syndrome weights `W(t)=Σ_{Kd=t}W_d` constant `Z0=2.415977352616=|H|θ^{-9}` for all343 t; offset counts39–65; D0 size39; sum343Z0=(1+2u)^9 | exact enumeration | §2; `01_quotient_theory.json` |
| Correct row law `q(s+Kd)W_d/Z0`, X syndrome~q; single-trie `q(Kd)W/Z0` valid only s=0/uniform/translation-invariant; mixtures require average of two X-syndrome tries | derivation/correction | §2 |
| All343 vertices same baseline R2 .006290758767,Rφ .516431575,RJ −.020822570,Rfull .003175785; uniform q R2=Rφ=6.3323947 | numeric/trie | §3 |
| g↔−g symmetry (171 unordered pairs); full automorphism classes not computed; non-concavity/unproven; pairwise/full-simplex minima not computed here | partial/open | §3 |
| Full Δ343 optimization; uniform proof R2/Rφ; negative counterexample | **OPEN** (w2/w4 scans) | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
