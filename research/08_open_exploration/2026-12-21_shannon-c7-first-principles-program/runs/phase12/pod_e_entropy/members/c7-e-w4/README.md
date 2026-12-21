# c7-e-w4 — Phase 12: Fourier-width H₂(q) refuted; n=3 LP scan finds larger counterexample

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 12; same roster) |
| Target | test `H₂(q)≤(n/3)ln7` (`q_ξ=|p̂(ξ)|²/Σ|p̂|²`, unnormalized DFT) at known u1-face/global candidates and n=3 LP vertices; compute `Σq²`, quartic ratio, `H₂(p)+H₂(q)`, collision `||p||²≤7^{-2n/3}` |
| Status | **Fourier-width lemma FALSE at n=1,2,3,4,5,6; n=3 LP scan finds larger counterexample.** True collision bound and Rényi-2 uncertainty hold at all tested points. EOH out of scope; corridor unchanged. |

## 0. Main results

1. **Known u1-face/global candidates — Fourier-width failures confirmed**
   (`outputs/fourier_width.json`, `scripts/01_fourier_width.py`). Let
   `T_n=(n/3)ln7`, `R4=Σ|p̂|⁴/(7^{5n/3}||p||₂⁴)=Σq²·7^{n/3}`; `H₂(q)≤T_n`
   ⇔ `R4≥1`. **9 of 18** tested known points fail:
   | point | n | H₂(q) | T_n | excess | Σq² | R4 | H₂(p) | H₂(p)+H₂(q) | ||p||² | 7^{-2n/3} |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | **p1** | 1 | .786152 | .648637 | +.137516 | .455594 | **.871521** | 1.465983 | 2.252135 | .230851 | .273276 |
   | **p2** | 2 | 1.806888 | 1.297273 | +.509614 | .164164 | **.600727** | 2.761876 | 4.568763 | .063173 | .074680 |
   | p1² | 2 | 1.572305 | 1.297273 | +.275031 | .207566 | .759548 | 2.931966 | 4.504270 | .053292 | .074680 |
   | **p1³** | 3 | 2.358457 | 1.945910 | +.412547 | .094566 | **.661962** | 4.397948 | 6.756405 | .012303 | .020408 |
   | **p1⊗p2** | 3 | 2.593040 | 1.945910 | +.647130 | .074792 | **.523546** | 4.227859 | 6.820899 | .014584 | .020408 |
   | p1⁴ | 4 | 3.144609 | 2.594547 | +.550062 | .043084 | .576914 | 5.863931 | 9.008540 | .002840 | .005577 |
   | p1²⊗p2 | 4 | 3.379192 | 2.594547 | +.784645 | .034075 | .456281 | 5.693841 | 9.073034 | .003367 | .005577 |
   | p2² | 4 | 3.613775 | 2.594547 | +1.019228 | .026950 | .360873 | 5.523752 | 9.137527 | .003991 | .005577 |
   | p1⁵ | 5 | 3.930761 | 3.243184 | +.687578 | .019629 | .502792 | 7.329914 | 11.260675 | .000656 | .001524 |
   Passing/equality points: **H hyperplane** n3 H₂(q)=ln7 exactly (`Σq²=1/7, R4=1`),
   **H×H** n6 H₂(q)=2ln7 exactly (`Σq²=1/49, R4=1`), linear K^⊥ n4/n5
   H₂(q)=ln7 (R4>1), uniform n1/n2/n3/n4/n6 H₂(q)=0. Values match lead quick
   values: p1 .78615230, p2 1.80688767, p1³2.35845689, p1⊗p2 2.59303997.
   Hence the Fourier-width sufficient lemma is **false for all n≥1** already
   (p1 and tensor powers); the failure at n=3 includes exact face vertices
   `p1³` and `p1⊗p2` (and LP vertices below).
2. **n=3 random-objective LP vertex scan** (`outputs/n3_lp_scan.json`,
   `scripts/02_n3_lp_scan.py`): 70 unique LP vertices of `P_3` sampled via
   random objectives + active box-character constraints; **all 70 LP vertices
   fail** `H₂(q)≤ln7`; adding 150 random convex mixtures gives **74/220**
   failures. **Maximum H₂(q)=2.982102983 at LPvertex7**, exceeding ln7=1.945910
   by **1.036193**; its `Σq²=.05068613` (quartic ratio **.3548029**), norm²
   `.01361386≤1/49=.02040816`. This is a larger Fourier-width counterexample
   than p1⊗p2 (2.59304). Collision bound holds at all 220 scan points; Rényi-2
   uncertainty holds at all 220; no collision/Rényi failures. (Random LP scan
   not exhaustive.)
3. **True collision bound `||p||²≤7^{-2n/3}` and Rényi-2 uncertainty
   `H₂(p)+H₂(q)≥n ln7` hold at every tested point** (18 known + 220 scan):
   no collision failures, no Rényi failures. Maximum norm among known points is
   H=1/49 exactly (equality); scan max norm .01361386<1/49. Equality in Rényi-2
   sum occurs at uniform, H, H×H, linear K^⊥ points (H₂(p)+H₂(q)=nln7 exactly);
   nonlinear p1,p2,p1³,p1⊗p2 have strict positive slack (e.g. p1 2.252135 vs
   1.945910, p2 4.568763 vs 3.891820). Thus the false q-width is compensated by
   larger H₂(p); this kills the Fourier-width route as stated but not the
   collision floor itself.
4. **Quartic inequality** `Σ|p̂|⁴≥7^{5n/3}||p||₂⁴` is exactly equivalent to
   `H₂(q)≤T_n` and fails at p1 (.8715), p2 (.6007), p1³(.6620), p1⊗p2(.5235),
   p1⁴(.5769), p1²⊗p2(.4563), p2²(.3609), p1⁵(.5028) and LPvertex7(.3548).
   No support for a corrected Fourier-width lemma from these tests; any
   corrected statement would have to account for H₂(p) above T_n.

## 1. Definitions / conventions

`p̂=fftn(p)` (numpy unnormalized), `q_ξ=|p̂(ξ)|²/Σ|p̂|²`,
`H₂(q)=−lnΣq²`, `H₂(p)=−ln||p||₂²`; `R4=Σq²·7^{n/3}` (equals the quartic
ratio by Parseval `Σ|p̂|²=7^n||p||²`). Collision bound
`||p||²≤7^{-2n/3}`. All logs natural.

## 2. Artifacts

* `scripts/01_fourier_width.py` → `outputs/fourier_width.json`, `.log`
* `scripts/02_n3_lp_scan.py` → `outputs/n3_lp_scan.json`, `.log`
**Read-only inputs:** phase-6 u1 known-product arrays, phase-7 subgroup stats,
prior briefs/syntheses. Only this member dir written; no pycache; no git.
No unconditional Θ claim; EOH out of scope; corridor unchanged.
