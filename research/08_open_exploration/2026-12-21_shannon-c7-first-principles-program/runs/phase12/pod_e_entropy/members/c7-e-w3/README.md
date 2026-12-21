# c7-e-w3 — Phase 12: Rényi-2 uncertainty vs the false Fourier-width lemma

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-104`) |
| Phase-12 target | theory of Rényi-2 uncertainty vs Fourier-width `H₂(q)≤(n/3)ln7`, quartic inequality, tensor factorization, why collision survives, corrected Fourier statements, cone tensor-generation |
| **Status** | **Fourier-width lemma is FALSE for every `n≥1`** (already `p1 n=1`, `p2 n=2`; and `p1^{⊗n}` for all n via tensor factorization). Rényi-2 uncertainty holds with positive slack. The collision bound `‖p‖²≤7^{-2n/3}` remains true at all these points; the false step was treating FW as necessary rather than only sufficient. The wildcard lower quartic inequality fails; Rényi uncertainty is an **upper** quartic inequality. No corrected q-only linear width bound can imply collision via uncertainty. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 1. Definitions and exact inequalities

Let `G=F7^n`, `N=|G|=7^n`, unnormalized `\hat p(ξ)=Σ_x p_x ζ^{ξ·x}` (`|Fp|` magnitudes match `np.fft.fftn`). Plancherel: `‖\hat p‖₂²=N‖p‖₂²`. Define
```
q_ξ = |\hat p(ξ)|² / ‖\hat p‖₂² = |\hat p(ξ)|²/(N‖p‖₂²),   Σ_ξ q_ξ=1,
H₂(q) = −ln Σ_ξ q_ξ²,   H₂(p)=−ln‖p‖₂².
```
Then `H₂(p)+H₂(q)=−ln(‖p‖₂² Σq²)`.

### 1.1 Rényi-2 uncertainty (true; upper quartic)

`H₂(p)+H₂(q) ≥ ln N`. Equivalently, using `Σq²=Σ|\hat p|⁴/(N²‖p‖₂⁴)` and `Σp=1`,
```
‖p‖₂² Σq² ≤ 1/N   <=>   Σ_ξ |\hat p(ξ)|⁴ ≤ N ‖p‖₂².
```
This is an **upper** bound on the Fourier quartic; it is standard finite-group Rényi-2 uncertainty. Verified on all points below (`renyi_upper_ok=True`, equality at delta/uniform and at hyperplane H).

### 1.2 Fourier-width lemma (false; lower quartic)

`H₂(q)≤(n/3)ln7` is equivalent to
```
Σq² ≥ 7^{-n/3} = N^{-1/3}   <=>   Σ_ξ |\hat p(ξ)|⁴ ≥ N^{2−1/3}‖p‖₂⁴ = N^{5/3}‖p‖₂⁴ = 7^{5n/3}‖p‖₂⁴.
```
(Ratio `Q4:=Σ|\hat p|⁴/(N^{5/3}‖p‖₂⁴)=Σq²·N^{1/3}=Σq²/7^{-n/3}`.) This is the wildcard "quartic inequality". **It is false** on `p1` n=1 and all tensor products.

### 1.3 The logical gap

Define
```
M_p := H₂(p) − (2/3)n ln7          (collision margin: M_p≥0 ⇔‖p‖²≤7^{-2n/3})
E_q := H₂(q) − (n/3)ln7            (negative of FW margin)
S   := H₂(p)+H₂(q)−n ln7 ≥0        (uncertainty slack)
```
Then identically `M_p = S − E_q`.
- FW `E_q≤0` ⇒ `M_p≥0` via `S≥0`: **one-way only.**
- The converse is false because `S` can be positive enough to compensate `E_q>0`.
At p1, p2, p1^3, p1⊗p2: `E_q>0` (FW fails) yet `S>E_q` so `M_p>0` (collision holds). This resolves "why q broader than n/3 yet collision holds": uncertainty slack absorbs the excess q width.

---

## 2. Exact computations (`01_fourier_width_theory.py` → `outputs/01_fourier_width_theory.json`)

Family: `p1` n=1 vertex, `p2` n=2 nonlinear vertex, `p1^2`, `p1^3`, `p1⊗p2`, `H` n=3 hyperplane, uniform, `p1^4`, `p2^2`. Source supports/weights from phase-0/phase-5/phase-9 (p1 support5; p2 n2 u1 minimizer weights; H uniform on `x0+2x1+3x2=0`).

| point | n | `H₂(p)` | `H₂(q)` | `S` (slack) | `E_q` (q excess) | `M_p` (collision margin) | FW? | `Σq²/7^{-n/3}` |
|---|---:|---:|---:|---:|---:|---:|:---:|---:|
| p1 |1|1.465983|0.786152|.306225|**.137516**|**.168709**|False|.87152|
| p2 |2|2.761876|1.806888|.676943|**.509614**|**.167329**|False|.60073|
| p1² |2|2.931966|1.572305|.612450|.275031|.337419|False|.75955|
| p1³ |3|4.397948|2.358457|.918675|**.412547**|**.506128**|False|.66196|
| p1⊗p2 |3|4.227859|2.593040|.983168|**.647130**|**.336038**|False|.52355|
| H |3|3.891820|1.945910|0|0|0|**True**|1.00000|
| uniform |1|1.945910|0|0|−.648637|.648637|True|1.91293|
| uniform |3|5.837730|0|0|−1.945910|1.945910|True|7.00000|
| p1⁴ |4|5.863931|3.144609|1.224900|.550062|.674837|False|.57691|
| p2² |4|5.523752|3.613775|1.353886|1.019228|.334658|False|.36087|

`M_p=S−E_q` to `1e−15` on every row. Fourier supports: p1 q support3 (qmax `.61883`), p2 support21 (qmax `.32305`), p1³ support27, p1⊗p2 support63, p1⁴ support81, p2² support441; H support7 uniform `q=1/7` (H₂(q)=ln7 exactly); uniform support1 `q=δ0` (H₂(q)=0). Rényi-2 uncertainty holds every row; p1 sum `2.252135≥ln7=1.945910`, p2 `4.568763≥2ln7=3.891820`.

### 2.1 Quartic values

`Σ|\hat p|⁴` (`lhs4`) vs false lower `N^{5/3}‖p‖₂⁴` (`wild_rhs`) vs true upper `N‖p‖₂²` (`renyi_upper`):

| point | lhs4 | false lower | true upper | upper ok | lower ratio |
|---|---:|---:|---:|:---:|---:|
| p1 |1.189702|1.365087|1.615957|yes|**0.87152 (FAIL)**|
| p2 |1.573026|2.618536|3.095485|yes|**0.60073 (FAIL)**|
| p1³ |1.683891|2.543788|4.219776|yes|**0.66196 (FAIL)**|
| p1⊗p2 |1.871432|3.574530|5.002170|yes|**0.52355 (FAIL)**|
| H |7.000000|7.000000|7.000000|yes|1.00000 (equality)|
| uniform n1 |1.000000|.522758|1.000000|yes|1.91293 (passes)|

So Rényi is an upper quartic inequality; the wildcard is a lower one. Both together would force `N^{5/3}‖p‖₂⁴≤N‖p‖₂² ⇔‖p‖²≤N^{-2/3}`, the collision target; the lower inequality is exactly what fails.

---

## 3. Tensor factorization and all-n failure of FW

For `p⊗r` on `G1×G2`, `\widehat{p⊗r}(ξ,η)=\hat p(ξ)\hat r(η)`; `‖\widehat{p⊗r}‖₂²=‖\hat p‖₂²‖\hat r‖₂²`, hence
```
q_{p⊗r}=q_p⊗q_r,   Σq_{p⊗r}²=(Σq_p²)(Σq_r²),
H₂(q_{p⊗r})=H₂(q_p)+H₂(q_r).
```
Because `p1` is a face point and tensor products of face points are face points (Fourier supports: modes with at least one coordinate ±3; product support lies in the allowed union), `p1^{⊗n}` is a face point/global minimizer at u1 for every n, with
```
H₂(q_{p1^{⊗n}})=n H₂(q_{p1})=n·.78615230 > n·.64863672 = (n/3)ln7   for every n≥1,
Σq²=0.45559442^n,  ratio to 7^{-n/3} =0.87152077^n→0.
```
So **FW fails for every n**, and the quartic ratio decays exponentially to 0. Verified numerically up to n=4: p1² H₂(q)=1.572305, p1³=2.358457, p1⁴=3.144609; ratios `.75955,.66196,.57691`; tensor checks exact to `≤8e−16` (`H₂(q)` additive, `Σq²` multiplicative). `p1⊗p2` similarly `.786152+1.806888=2.593040` at n=3. Products do not cure the lemma; they amplify the additive excess `E_q`.

Collision still holds because uncertainty slack is also additive: `S(p⊗r)=S(p)+S(r)`, so `M_p=S−E_q` remains positive; for p1^{⊗n}, `S=n·.306225`, `E_q=n·.137516`, `M_p=n·.168709>0`. Actual collision holds with margin `e^{-n·.168709}`.

---

## 4. Corrected / possible Fourier statements

1. **No q-only linear Fourier-width bound can imply collision via Rényi uncertainty.** If one had `H₂(q)≤C n` for all face p with constant `C`, uncertainty gives `H₂(p)≥(ln7−C)n`; to imply `H₂(p)≥(2/3)nln7` one needs `C≤(ln7)/3=.648637`. But p1^{⊗n} gives `H₂(q)/n=.78615230>.648637` for every n, so any valid q-only linear bound has `C≥.7861523`, which yields only `H₂(p)≥1.159758n<(2/3)nln7=1.297273n`. Hence no corrected Fourier-width statement of this form can prove collision. (In fact p2^n gives `C≥.903444` if that family is used.)
2. **What is true: linear-Fourier-support (linear-code) subclass.** If Fourier support of p lies in a linear subspace `K⊆A_allowed` then `dim K≤n/3` (polynomial method, phase 7), q is supported on K (size `7^{dimK}`), and `H₂(q)≤ln|K|=dimK·ln7≤(n/3)ln7`; FW holds and collision follows. Hyperplane H achieves equality (`q` uniform on 7 frequencies, `H₂(q)=ln7`); uniform `q=δ0` also has `H₂(q)=0`. But nonlinear face points `p1,p2` are outside this subclass, and `p1` is a nonlinear extreme ray at n=1, so linear-subspace Fourier width is not general.
3. **Uncertainty itself is the only universal quartic statement found:** `Σ|\hat p|⁴≤N‖p‖₂²` (upper). Combined with collision `‖p‖²≤N^{-2/3}` it would give `Σ|\hat p|⁴≤N^{1/3}`? Not useful. No valid lower bound of the wildcard form was found; the exact lower quartic would be equivalent to the open collision bound (`Σ|\hat p|⁴≥N^{5/3}‖p‖⁴` is *equivalent* to H₂(q)≤(n/3)ln7, which both implies collision and is strictly stronger than it at p1/p2).
4. **Factorization of quartic ratio:** `Q4=Σq²/7^{-n/3}` is multiplicative under tensor products; since `Q4(p1)=.87152<1`, `Q4(p1^{⊗n})=.87152^n→0`; no tensor power restores it. Mixtures/positive sums are not covered by this multiplicative factorization; q for a sum is not a mixture of q's, and H₂(q) is not additive under sums. Thus even a cone-generation claim would not by itself prove FW for mixtures.

---

## 5. Cone tensor-generation claim

Let `C_n={p≥0: supp(\hat p)⊆A_allowed}` (cone; `P_n=C_n∩{sum=1}`). Even if one tries to generate `C_n` from tensor products of lower-n extreme rays, the Fourier-width route is already dead because a generator `p1∈C_1` violates FW (and tensor products amplify it). Moreover `C_2` is **not** the cone generated by tensor products of `C_1` extreme rays: `p2` is a vertex of `P_2` (hence an extreme ray of `C_2`, support21, box-character rank21; phase 8/12) and is not a product of `n=1` face points (n1 face vertices have support5 or uniform support7, products of two n1 rays have supports 25,35,49, not21; and p2's weights are nonuniform). So the nonlinear extreme rays are genuinely new at n=2 and cannot be obtained by tensoring n=1 rays. Besides, `H₂(q)` is additive only for tensor products, not for positive sums, so cone generation would not preserve FW anyway. No tensor-generation theorem is needed (or can rescue) the false FW lemma.

---

## 6. Status and least falsifiers

- **Refuted:** Fourier-width `H₂(q)≤(n/3)ln7` for all n≥1: p1 n=1, p2 n=2, p1³ and p1⊗p2 n=3, p1^4/p2² n=4, and p1^{⊗n} for every n. Wildcard lower quartic inequality fails correspondingly. The claimed equivalence FW⇔collision is false; only FW⇒collision is valid.
- **Not refuted / open:** collision bound `‖p‖²≤7^{-2n/3}` (equiv H₂(p)≥(2/3)nln7), weak TRMI, true entropy gap `H−L_n≥c n`; all known points pass. No corrected q-only linear width bound can imply collision (proof in §4.1); a genuinely new route must use p directly (positivity/entropy/vertex structure), not a universal upper bound on Fourier width.
- Independent verification of lead/w1/w2 values: p1 H₂(q)=.78615230, p2=1.80688767, p1³=2.35845689, p1⊗p2=2.59303997, H=ln7=1.94591015; Rényi sums and tensor checks agree to `≤8e−16`.

No unconditional Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 7. Artifacts and reproduction

Under `runs/phase12/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_fourier_width_theory.py` → `outputs/01_fourier_width_theory.json` | DFT/q statistics for p1,p2,p1²,p1³,p1⊗p2,H,uniform,p1⁴,p2²; H₂(p),H₂(q), S,E_q,M_p, quartic lhs/upper/lower, supports/qmax, tensor-factorization checks and p1^n ratios |
| `README.md`, `submission.json` | theory and machine-readable submission |

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only inputs: phase-0 w1 `outputs/n2_minimizers.json`. No pycache, no network, no writes outside this directory. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 8. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Rényi-2 uncertainty `H₂(p)+H₂(q)≥nln7` ⇔ upper quartic `Σ|\hat p|⁴≤N‖p‖₂²`; holds all rows | exact/numeric | §1.1; `01_fourier_width_theory.json` renyi_upper_ok all |
| Fourier-width `H₂(q)≤(n/3)ln7` ⇔ lower quartic `Σ|\hat p|⁴≥N^{5/3}‖p‖₂⁴` is false: p1 .786152>.648637, p2 1.806888>1.297273, p1³ 2.358457>ln7, p1⊗p2 2.593040>ln7, p1⁴/p2² n4 fail | numeric/exact | §2; `01_fourier_width_theory.json` |
| `M_p=S−E_q`, FW⇒collision one-way only; FW not necessary; collision holds at p1/p2/products because S>E_q | exact identity + numeric | §1.3/§2; all rows |
| Tensor factorization `q_{p⊗r}=q_p⊗q_r`, `H₂(q)` additive, `Σq²` multiplicative; p1^{⊗n} violates FW for every n, ratio `.87152^n→0` | exact + numeric n≤4 | §3; tensor checks ≤8e−16 |
| No q-only linear width bound `H₂(q)≤Cn` can imply collision; would need C≤(ln7)/3 but p1 forces C≥.786152 | proved | §4.1 |
| Linear Fourier-support subclass: q supported on linear K, dimK≤n/3 ⇒FW holds; H equality, uniform q=δ0 | proved | §4.2; phase7 polynomial lemma |
| Cone C₂ not generated by tensor products of C₁ extreme rays (p2 vertex support21 non-product); H₂(q) nonadditive under sums | argument | §5; phase8/12 p2 rank/non-product |
| True collision bound / face H₂ floor / weak TRMI | **OPEN** (not refuted) | §6 |
| Any Θ(C7) corridor movement | none | — |
