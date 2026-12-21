# c7-e-w1 — Phase 12: independent Fourier-width H2(q) verification

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 12 (`task-104`) |
| Target | Independently verify Fourier-width lemma `H2(q)≤(n/3)ln7` for `p∈P_n=ker R_n∩Δ` at `s=u1`: compute `H2(q)`, `Σq²`, q-support, quartic ratio, collision floor on `p1,p2,p1^3,p1⊗p2,H,uniform` and products |
| Status | **Fourier-width lemma REFUTED** on exact global minimizers: `p1` n1, `p2` n2, `p1^3` and `p1⊗p2` n3, and products all have `H2(q)>(n/3)ln7` / `Σq²<7^{-n/3}`. Hyperplane H is equality `ln7`; uniform gives `0`. True collision bound and Rényi-2 uncertainty still hold at all these points |
| Corridor | unchanged unconditional `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior reports: [README_phase11.md](README_phase11.md),
[README_phase10.md](README_phase10.md), [README_phase9.md](README_phase9.md),
[README_phase8.md](README_phase8.md), [README_phase7.md](README_phase7.md),
[README_phase6.md](README_phase6.md), [README_phase5.md](README_phase5.md). Natural
logs throughout.

---

## 0. Definitions, DFT convention and equivalence

For `p` on `G=(Z/7)^n`, unnormalized DFT
```
\hat p(ξ) = Σ_{x∈G} p_x exp(2πi ξ·x/7),   q_ξ = |\hat p(ξ)|² / ||\hat p||₂².
```
`np.fft.fftn(p.reshape((7,)*n))` computes this (sign convention irrelevant for
magnitudes). Parseval: `||\hat p||₂² = 7^n ||p||₂²` and `Σq=1`.
```
H2(q) = -ln Σ_ξ q_ξ²,     Σ q_ξ² = Σ|\hat p|⁴ / (Σ|\hat p|²)².
```
Fourier-width target: `H2(q) ≤ (n/3)ln7`, equivalently
`Σq² ≥ 7^{-n/3}`. The quartic form
`Σ|\hat p|⁴ ≥ 7^{5n/3}||p||₂⁴` is the **same** inequality (using
`||\hat p||₂²=7^n||p||₂²`); define `ratio = Σq² / 7^{-n/3}` (= normalized
quartic); target holds iff `ratio≥1`. `H2(p)=-ln||p||₂²`; Rényi-2 uncertainty
is `H2(p)+H2(q)≥n ln7`; collision floor is `H2(p)≥(2/3)n ln7`
(`||p||₂²≤7^{-2n/3}`).

At `s=u1`, `P_n=ker R_n∩Δ` (all points global minimizers, `m_n=theta^{-n}`).
Membership check: `W_{u1}^{tensor n} p=theta^{-n}1`, `p≥0`, `Σp=1`.
Artifact: `scripts/fourier_width_check.py` -> `outputs/fourier_width_check.json`.

---

## 1. Exact face points and normalization/global membership

- **p1 (n=1):** exact support `{0,1,2,3,5}`,
  ```
  den=5-u-u²,
  p1[0]=p1[3]=1/den,
  p1[1]=p1[2]=(1-u)/den,
  p1[5]=(1+u-u²)/den,
  u=u1, sum=1.
  ```
  Numeric values `[.241717353090,.107574342326,.107574342326,.241717353090,0,
  .301416609168,0]`; `W_{u1}p1=theta^{-1}1` residual `5.55e-17`; global.
- **p2 (n=2):** support 21 from phase-0 nonlinear vertex. Exact weights are
  elements of `Q(u)` (`u³-2u²-u+1=0`); solved the 22×22 KKT linear system over
  `Q(u)` in `scripts/exact_p2_weights.py` -> `outputs/exact_p2_weights.json`.
  Examples: `p2[(0,0)]=p2[(0,5)]=-1/49+(10/49)u-(4/49)u²`;
  `p2[(0,4)]=(4/49)-(5/49)u+(2/49)u²`;
  `p2[(1,2)]=5/49-(1/49)u-(1/49)u²`;
  `p2[(2,2)]=p2[(2,3)]=9/49-(20/49)u+(8/49)u²`.
  Max weight difference vs stored p2 `5.69e-16`; `m=theta^{-2}=.090851972282`;
  `W_{u1}^{tensor2}p2=theta^{-2}1` residual `4.30e-16`; global.
- **H (n=3):** exact `p=1/49` on `H={x0+2x1+3x2=0 mod7}` (support49).
  Exact field verification `W_{u1}^{tensor3}p=theta^{-3}1` for all343 states
  in `Q(u)` (Phase 6 `outputs/u1_hyperplane_counterexample.json`); residual
  `1.04e-17`; global.
- **uniform (n=1,2,3):** `p=1/7^n`; `W_{u1}^{tensor n}p=theta^{-n}1` residual
  `≤4.2e-17`; global at u1 (non-vertex for n≥2).
- **Products** `p1⊗p1`, `p1^3`, `p1⊗p2`, `p2⊗p1`, `p1^4`, `p2^2`,
  `p1×p2×p1`: products of global minimizers at u1 are global at u1 because
  `m_{n1+n2}(u1)=theta^{-(n1+n2)}` and energies multiply. For n=2,3 all have
  `Wp=theta^{-n}1` residual `≤1.4e-16`; for n=4 global by factorization
  (no full 2401 matrix residual needed).

---

## 2. H2(q), Σq², q-support and quartic values

All values from `outputs/fourier_width_check.json` (double precision; p2 input
recovered to 5.7e-16). Targets: n=1 `.64863672`, n=2 `1.29727343`,
n=3 `1.94591015=ln7`, n=4 `2.59454687`. Collision target `7^{-n/3}`:
n1 `.52275796`, n2 `.27327588`, n3 `.14285714=1/7`, n4 `.07467971`.

| point | n | supp | H2(p) | q-supp | Σq² | H2(q) | target | margin | quartic ratio | H2(p)+H2(q) / nln7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **p1** | 1 | 5 | 1.465983 | 3 | .45559442 | **.78615230** | .64863672 | **+.13751558** | .871521<1 | 2.252135/1.945910 |
| uniform n1 | 1 | 7 | 1.945910 | 1 | 1 | 0 | .64863672 | −.64863672 | 1.912931 | 1.945910/1.945910 |
| p1⊗p1 | 2 | 25 | 2.931966 | 9 | .20756628 | **1.57230459** | 1.29727343 | +.27503116 | .759548 | 4.504270/3.891820 |
| **p2** | 2 | 21 | 2.761876 | 21 | .16416428 | **1.80688767** | 1.29727343 | **+.50961424** | .600727<1 | 4.568763/3.891820 |
| uniform n2 | 2 | 49 | 3.891820 | 1 | 1 | 0 | 1.29727343 | −1.29727343 | 3.659306 | 3.891820/3.891820 |
| **p1³** | 3 | 125 | 4.397948 | 27 | .09456604 | **2.35845689** | 1.94591015 | **+.41254674** | .661962<1 | 6.756405/5.837730 |
| **p1⊗p2** | 3 | 105 | 4.227859 | 63 | .07479233 | **2.59303997** | 1.94591015 | **+.64712982** | .523546<1 | 6.820899/5.837730 |
| p2⊗p1 | 3 | 105 | 4.227859 | 63 | .07479233 | **2.59303997** | 1.94591015 | +.64712982 | .523546 | 6.820899/5.837730 |
| H hyperplane | 3 | 49 | 3.891820 | 7 | .14285714 | **1.94591015** | 1.94591015 | 0 (equality) | 1.000000 | 5.837730/5.837730 |
| uniform n3 | 3 | 343 | 5.837730 | 1 | 1 | 0 | 1.94591015 | −1.94591015 | 7.000000 | 5.837730/5.837730 |
| p1⁴ | 4 | 625 | 5.863931 | 81 | .04308376 | **3.14460919** | 2.59454687 | +.55006232 | .576914<1 | 9.008540/7.783641 |
| p2² | 4 | 441 | 5.523752 | 441 | .02694991 | **3.61377534** | 2.59454687 | +1.01922847 | .360873<1 | 9.137527/7.783641 |
| p1×p2×p1 | 4 | 525 | 5.693841 | 189 | .03407497 | **3.37919226** | 2.59454687 | +.78464540 | .456281 | 9.073034/7.783641 |

**Confirmations:**
1. **All non-uniform/non-H points fail the Fourier-width lemma**:
   `H2(q)>(n/3)ln7` and `Σq²<7^{-n/3}` (quartic ratio <1) for p1, p1⊗p1, p2,
   p1³, p1⊗p2, p1⁴, p2², p1×p2×p1. p1 already fails at n=1; at n=3 the exact
   face points `p1³` (q-support27) and `p1⊗p2` (q-support63) are explicit
   counterexamples to `H2(q)≤ln7`. Hyperplane H is equality (`H2(q)=ln7`,
   `Σq²=1/7`, q uniform on 7 frequencies); uniform p has q=δ0 and H2(q)=0.
2. **Tensor factorization:** for products `q_{p⊗r}=q_p⊗q_r`, so q-support
   counts multiply and `H2(q)` and `Σq²` are additive/multiplicative in the
   appropriate way: p1⊗p2 `H2q=.78615230+1.80688767=2.59303997`, qsupp
   `3·21=63`; p1³ `3·.78615230=2.35845689`, qsupp `3³=27`; p1⁴ `4·.78615230
   =3.14460919`, qsupp81; p2² `2·1.80688767=3.61377534`, qsupp441.
3. **p1 q weights exact structure:** Fourier support `{0,3,4}`;
   `|\hat p1|²=[1,0,0,.30797853,.30797853,0,0]`; normalized q weights
   `[.61882833,.19058584,.19058584]`; `Σq²=.4555944194`,
   `H2(q)=.7861522963`.
4. **Rényi-2 uncertainty holds** at every row:
   `H2(p)+H2(q)≥n ln7` (values in table; equality at uniform n1/n2/n3 and
   hyperplane H; strict elsewhere). So the failure is solely the proposed
   Fourier-width upper bound, not uncertainty.
5. **True collision floor still holds at these points**:
   `H2(p)≥(2/3)n ln7` for all rows — p1 `1.465983≥1.297273`;
   p2 `2.761876≥2.594547`; p1³ `4.397948≥3.891820`;
   p1⊗p2 `4.227859≥3.891820`; H equality `3.891820`; uniform n3
   `5.837730≥3.891820`; p1⁴ `5.863931≥5.189094`; p2² `5.523752≥5.189094`.
   Thus the Fourier-width implication
   `H2(q)≤(n/3)ln7 ⇒ collision floor` is valid one-way but its hypothesis is
   false; collision bound itself remains unrefuted at these points.

---

## 3. Consequences / status

- **Wildcard Fourier-width lemma is false for all n≥1** already at u1 face:
  n=1 p1, n=2 p2, n=3 exact global vertices p1³ and p1⊗p2 (and products all
  n); uniform u1 also fails for n≥2. The quartic inequality
  `Σ|\hat p|⁴≥7^{5n/3}||p||₂⁴` fails at the same points (quartic ratio <1).
- **No contradiction with collision bound:** at all these points H2(p) is
  above the collision floor; the valid route would need a different proof of
  `||p||²≤7^{-2n/3}`, not the false Fourier-width upper bound.
- No unconditional Theta claim; EOH out of scope. Missing all-n lemma remains
  collision/H2 floor or any positive entropy gap / weak TRMI; Fourier-width
  route as proposed is dead.

---

## 4. Artifacts / reproduction

From `runs/phase12/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-12 scripts/artifacts:
- `scripts/fourier_width_check.py` -> `outputs/fourier_width_check.json`
- `scripts/exact_p2_weights.py` -> `outputs/exact_p2_weights.json`
Copied Phase-0..11 scripts/outputs remain in this directory; no pycache,
network, installs, git; writes only this member directory.

---

## 5. Handoff to lead

- Independently confirmed all reported failures: p1 H2q `.78615230` vs `.64863672`;
  p2 `1.80688767` vs `1.29727343`; p1³ `2.35845689` vs ln7 `1.94591015`;
  p1⊗p2 `2.59303997` vs ln7; p1² `1.57230459`; p1⁴ `3.14460919`; p2²
  `3.61377534`. H equality ln7; uniform 0; Rényi-2 sum holds; collision floor
  holds at all rows.
- q supports multiply (3,9,27,81; 21;63;441); quartic ratios p1 `.871521`,
  p2 `.600727`, p1³ `.661962`, p1⊗p2 `.523546` (<1 failures).
- Exact p1 formula and exact algebraic p2 weights in Q(u) verified; membership
  Wp=theta^{-n}1 residuals ≤4.3e-16; products global by energy factorization.
