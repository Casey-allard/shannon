# c7-e-w2 — Phase 12: Fourier-width lemma `H2(q)≤(n/3)ln7` is FALSE; vertex rank verification + n=3 LP sample

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-104`) |
| Target | verify p1,p2,p1^3,p1⊗p2 are vertices/extreme rays via box-character rank; compute H2(q) for them/products and sampled n=3 LP vertices of P3; tensor factorization |
| Status | **REFUTATION confirmed** — p1,p2,p1^2,p1^3,p1⊗p2 (and H) pass the `V_S` rank=T−1 vertex criterion; `H2(q)>(n/3)ln7` at p1 (n1), p2/p1² (n2), p1³/p1⊗p2 and ALL 80 sampled n3 LP vertices; maximum sampled H2(q)=2.92312809 at LP_6 > p1³ 2.35845689 and p1⊗p2 2.59303997. Collision bound and Rényi-2 uncertainty still hold. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_fourier_width_vertices.py`, `outputs/01_fourier_width_vertices.json` |

---

## 0. Vertex rank verification and H2(q) values

Convention: unnormalized DFT `\hat p(ξ)=Σ_x p_x ζ^{ξ·x}` (numpy `fftn`),
`q_ξ=|\hat p(ξ)|²/||\hat p||₂²`, `H2(q)=−ln Σ q_ξ²`, target `(n/3)ln7`.

Vertex criterion verified with `V_S` rows = box characters `B^n\{0}`,
`B={0,±1,±2}`; `rank(V_S)=T−1`, nullity1, positive nullvector `p`:

| point | n | support T | rank V | nullity | Vp residual | all p>0 | `H2(q)` | target `(n/3)ln7` | excess |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | ---: | ---: | ---: |
| p1 | 1 | 5 | 4 | 1 | 3.51e−16 | yes | **.78615230** | .64863672 | **+.13751558** |
| p2 | 2 | 21 | 20 | 1 | 1.79e−15 | yes | **1.80688767** | 1.29727343 | **+.50961424** |
| p1² | 2 | 25 | 24 | 1 | 4.17e−16 | yes | **1.57230459** | 1.29727343 | **+.27503116** |
| p1³ | 3 | 125 | 124 | 1 | 3.83e−16 | yes | **2.35845689** | 1.94591015 | **+.41254674** |
| p1⊗p2 | 3 | 105 | 104 | 1 | 1.78e−15 | yes | **2.59303997** | 1.94591015 | **+.64712982** |
| hyperplane n3 | 3 | 49 | 48 | 1 | — | yes | **1.94591015** | 1.94591015 | **0 (equality)** |
| uniform n3 | 3 | 343 | — | — | — | yes | **0** | 1.94591015 | −1.94591015 |

- `p1` is the exact n=1 face vertex (support `{0,1,2,3,5}`, min-H; exact
  algebraic formula available); its rank check is numeric SVD at 1e−16
  residual. `p2` is the stored nonlinear n=2 vertex (support21); p1³ and
  p1⊗p2 are products of face vertices and are in P3 with energy `theta^{-3}`.
- p1⁴ (n=4, support625) and p2² (n=4, support441) also fail the target:
  `H2(q)=3.14460919` vs target2.59454687 (excess+.55006), and
  `H2(q)=3.61377534` vs2.59454687 (excess+1.01923); rank criterion not
  directly computed for these large supports (products of vertices).
- **Hence the Fourier-width lemma `H2(q)≤(n/3)ln7` is false already at n=1
  (p1), n=2 (p2,p1²), and at n=3 exact face vertices p1³,p1⊗p2; the quartic
  inequality `Σ|p̂|⁴≥7^{5n/3}||p||₂⁴` fails at them.**

## 1. n=3 LP vertex sample of P3: H2(q) distribution

Sample: all 56 n=3 hyperplane coset points (8 stable lines ×7 cosets) + 80
random LP vertices of `{p≥0: W_{u1}^{⊗3}p=theta^{-3}1}` (HiGHS; residual
<1e−7); total **136** points. `H2(q)` computed for each:

- **Pass `H2(q)≤ln7`:** 56 (all hyperplane cosets, equality `ln7`).
- **Fail `H2(q)>ln7`:** **80** (all random LP vertices).
- **Max H2(q)=2.9231280896** at `LP_6` (excess `+.97721794` over ln7); this is
  **larger than p1³ (2.35845689) and p1⊗p2 (2.59303997)**. Thus the largest
  counterexample found in this sample is the n3 LP vertex `LP_6`, not just
  the products.
- **Min H2(q)=ln7=1.9459101491** (hyperplane cosets); uniform gives 0.
- `any_above_p1^3=true`, `any_above_p1_x_p2=true`.
- The sample is not exhaustive; LP vertices of P3 are many and the listed
  LP vertices are a random subset. Known products p1³/p1⊗p2 are not from this
  LP sample but are separately verified vertices.

## 2. Tensor-product factorization

Unnormalized DFT factorizes on product distributions; normalization is
multiplicative, so `q_{p⊗r}=q_p⊗q_r`, `Σq²` multiplies, and
`H2(q_{p⊗r})=H2(q_p)+H2(q_r)`:

| product | direct H2(q) | sum of factors | diff |
| :--- | ---: | ---: | ---: |
| p1² | 1.572304593 | 1.572304593 | 0 |
| p1³ | 2.358456889 | 2.358456889 | −4e−16 |
| p1⁴ | 3.144609185 | 3.144609185 | −4e−16 |
| p1⊗p2 | 2.593039965 | 2.593039965 | 0 |
| p2² | 3.613775338 | 3.613775338 | 0 |

Also observed: q support p1³ = 3³=27; p1⊗p2 = 3×21=63; p1⁴=81=p2? q support 3⁴;
q support p2=21; p1 q support3.

## 3. What remains true / not killed

- Rényi-2 uncertainty `H2(p)+H2(q)≥n ln7` holds at all these points:
  p1 `1.46598276+.78615230=2.25213506≥ln7=1.94591015`;
  p2 `2.76187581+1.80688767=4.56876348≥2ln7=3.89182030`;
  p1³ `4.39794829+2.35845689=6.75640518≥3ln7=5.83773045`;
  p1⊗p2 `4.22785857+2.59303997=6.82089854≥3ln7`.
- The true collision bound `||p||²≤7^{-2n/3}` holds at these points even though
  `H2(q)` fails: p1 norm²=.230851≤7^{-2/3}=.39685; p2=.063173≤.074680;
  p1³=.0123026≤.020408; p1⊗p2=.0145836≤.020408. So the Fourier-width lemma
  is a false sufficient condition; its failure does **not** refute the
  collision/entropy floors or TRMI.
- No unconditional Theta claim; EOH out of scope; corridor unchanged.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase12/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_fourier_width_vertices.py
```

| file | content |
| :--- | :--- |
| `scripts/01_fourier_width_vertices.py` → `outputs/01_fourier_width_vertices.json` | vertex rank checks, DFT/H2(q) values, tensor factorization, n3 LP sample distribution |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

## 5. Handoff to `c7-pod-e`

- **Fourier-width lemma `H2(q)≤(n/3)ln7` is FALSE:** p1 n1 H2q=.78615230
  (excess+.13752), p2 n2=1.80688767 (+.50961), p1² n2=1.57230459 (+.27503),
  p1³ n3=2.35845689 (+.41255), p1⊗p2 n3=2.59303997 (+.64713); p1⁴ n4
  3.14460919, p2² n4 3.61377534. All known products pass true collision bound.
- **Vertex verification:** p1 T5 rank4, p2 T21 rank20, p1² T25 rank24,
  p1³ T125 rank124, p1⊗p2 T105 rank104, H n3 T49 rank48; nullity1 positive
  nullvector; residuals ≤1.8e−15. Thus p1,p2,p1³,p1⊗p2 are vertices/extreme
  rays and exact (algebraic/numeric) counterexamples at n=1,2,3.
- **n3 LP sample:** 136 points; 56 pass (hyperplane cosets equality ln7),
  80 fail (all random LP vertices); max H2q=2.92312809 at LP_6 > p1³ and
  p1⊗p2; min ln7. So larger n3 counterexamples exist among LP vertices.
- **Tensor factorization:** H2q additive and Σq² multiplicative for products
  (p1², p1³, p1⁴, p1⊗p2, p2² exact to 1e−15).
- No new obstruction to TRMI/entropy floors beyond killing this Fourier-width
  sufficient lemma; no finite-only Theta claim; EOH out of scope; corridor
  unchanged.
