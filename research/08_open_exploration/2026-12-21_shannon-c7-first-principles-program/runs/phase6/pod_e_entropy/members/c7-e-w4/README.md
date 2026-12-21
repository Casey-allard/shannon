# c7-e-w4 — Phase 6: boundary KKT search, independent-set barrier, s=u1 face optimization

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 6; same roster) |
| Target | Boundary KKT counterexamples at n=2/3/4 in `s∈[u1,3/5]`; optimize TRMI(1/8) on the `s=u1` global-minimizer face `ker R_n∩Δ`; entropy/collision floors; cheap global-certification check |
| Status | **partial; all-KKT/SOSC TRMI/RENYI/RENYI-LP REFUTED over closed window** by the same hyperplane `p_H` (support 49): at s=3/5 exact rational it is boundary KKT with strict SOSC, β=.116944948<1/8, RENYI(3/2)=.90317<1, RENYI-LP fails; at s=u1 it is a certified-global counterexample (β=.09341109195). Our/others' KKT searches missed `p_H`. Remaining open target: **global-minimizer** TRMI/RENYI only on `(u1,3/5]`. `p_H` is not global for s>u1. Independent-set `Δ=0` barrier still valid. EOH out of scope; corridor unchanged. |

> ## FINAL CORRECTION — s=u1 face counterexample (exact, certified global; w2/w5/lead)
>
> The statements in this file that “no `s=u1` face violation exists” and that the
> face entropy/collision floors hold are **RETRACTED**. An exact-verified
> certified-global counterexample at `n=3, s=u1` was found by w2/w5/lead and was
> missed by our LP-vertex/convex sampling:
> `H = {x∈F7^3 : x0 + 2 x1 + 3 x2 ≡ 0 (mod 7)}`, `|H|=49`,
> `p = uniform(1/49)` on `H`. Then `p ∈ ker R_3 ∩ Δ = Argmin_3(u1)` and
> `m_3(u1)=θ^{-3}`, so `p` is a **GLOBAL minimizer at s=u1**.
> Exact values reported: TRMI ratio **β = .09341109195 < 1/8**; RENYI(3/2)
> ratio **.718453 < 1**; face entropy floor `Δ = .09801 < .1499077359` **FAILS**;
> collision floor `q_x = .74525 > θ^{-3/8}=.637805` **FAILS**.
> Consequently global-minimizer TRMI(1/8) and RENYI(3/2) are **REFUTED at the
> window endpoint s=u1**. Our sampled points (p1, p2, products, random LP
> vertices/mixes) pass only as individual points; they did not cover the
> subgroup vertex `H`. At first the range `s>u1` was thought open; see the
> **FURTHER CRITICAL CORRECTION below**: `p_H` is also boundary KKT+SOSC on
> `s>u1`, so all-KKT/SOSC TRMI/RENYI is refuted there as well; only
> **global-minimizer TRMI/RENYI on `(u1,3/5]`** remains open. The
> independent-set barrier for `Δ=0` KKT points at `s>u1` is unaffected.

> ## FURTHER CRITICAL CORRECTION — p_H is boundary KKT for s>u1 too (all-KKT/SOSC refuted)
>
> The same hyperplane point `p_H` (uniform on the 49-point subgroup
> `H={x0+2x1+3x2=0}`, support 49) is **boundary KKT with strict SOSC for all
> `s∈[u1,.6]`**. At `s=3/5`, exact rational certificate (from lead/w1/w5):
> `m = 179/6125`, `Wp = m` on all 49 H states, off-support minimum
> `Wp = 192/6125 > m` (slack `13/6125`). At this s=.6 point:
> **TRMI ratio `.116944948 < 1/8`; RENYI(3/2) ratio `.90317 < 1`;
> RENYI-LP fails.** Thus **ALL-KKT/SOSC TRMI(1/8), RENYI(3/2) and RENYI-LP are
> REFUTED for s>u1 as well** (exact at s=.6; on `(u1,~.614]` by w1).
> Our and others' KKT searches missed `p_H` (support 49). `p_H` is **NOT
> global** for s>u1 (`m_H=.02922449 > p* .02843799` at s=.6). Therefore the
> **remaining open target is GLOBAL-MINIMIZER TRMI/RENYI only on
> `(u1,3/5]`** (not all KKT). The universal all-KKT constant cap over the closed
> window is now `≤.0934110919` (with limit `.116944948` from the open s>u1
> boundary points). The independent-set `Δ=0` barrier below remains valid but
> only covers that subclass; it does not see `p_H`.

## 0. Outcome in one screen

1. **KKT search outcome — RETRACTED as a negative statement.** Our
   simulated-annealing/small-support searches did not find a KKT falsifier at
   n=2,3,4: n=2,s=.6 stays β=.16360081 (S20); n=3,s=.6 p* stays β=.14528833,
   S62 stays β=.12729784 (support62, exact rational KKT verified phase5), S65
   improves only to β=.13532328; random small supports (n=3 2500 size2–15,
   n=4 600 size2–10) gave zero feasible KKT points. **But w2/w5/lead found the
   missed boundary KKT point `p_H` (support49, exact rational at s=.6,
   β=.116944948<1/8, RENYI(3/2)=.90317<1) which is KKT with strict SOSC for all
   s∈[u1,.6]**. Hence all-KKT/SOSC TRMI/RENYI/RENYI-LP are REFUTED; the search
   was incomplete, not evidence for the all-KKT statement. Products of KKT
   points still only give weighted-average β.
2. **New analytic barrier for `Δ=0` KKT points (independent-set KKT).**
   Uniform p on an independent set S (|S|=k) gives `W_SS=I`, `m=1/k`, `Δ=0`,
   `I_q=ln k>0`, so any such KKT point violates TRMI. KKT off-support requires
   `cov(y)=∑_{x∈S}W_s^n(y,x)≥1` for all y∉S. Summing:
   `∑_{y∉S}cov(y)=k((1+2s)^n−1)`, so necessarily
   `k(1+2s)^n ≥ 7^n` (average coverage ≥1). At `s∈[u1,.6]`:
   - n=1: `k≥7/(1+2s)` gives k≥3.18 at s=.6 > α_1=3: impossible.
   - n=2: `k≥49/(1+2s)^2` gives k≥10.124 at s=.6 > α_2=10: impossible.
   - n=3: at s=.6 `k≥343/2.2^3=32.213` ⇒ only k=33 possible (s=u1 needs
     k≥36.52>α_3). All 1016 Aut(C7³)-orbits of 33-codes were exhaustively
     checked in W6_SP (`search/upper/c7_cube_33_orbits.txt`): every one has an
     outside vertex with coverage 0.6<1 (best minimum coverage 0.6). Hence
     **no independent-set KKT point at n=3 in the window**.
   - n=4: at s=.6 `k≥2401/2.2^4=102.495` ⇒ only k∈{107,108} could work
     (α_4=108); at s=u1 k≥121.15>108 impossible. The k=107/108 coverage
     question remains open (not searched exhaustively).
   `scripts/02_indep_kkt_barrier.py`, `outputs/indep_kkt_barrier.json`.
   This barrier is valid for the `Δ=0` independent-set subclass only; `p_H` has
   Δ>0 and is a boundary KKT falsifier not excluded by it.
3. **`s=u1` face (all points are global minimizers): FLOORS/TRMI FALSE —
   exact certified-global counterexample `H` (see FINAL CORRECTION above).**
   Our sampled points below pass, but they are NOT exhaustive. Known face points:
   | point | n | Δ | q_x | β=Δ/(I_q/n) | RENYI(3/2) | LP margin |
   |---|---:|---:|---:|---:|---:|---:|
   | p1 | 1 | .328376 | .765887 | .309380 | 2.441163 | 1.550878 |
   | p2 | 2 | .224005 | .695342 | .206456 | 1.627585 | 1.381997 |
   | p1⊗p1 | 2 | .328376 | .586583 | .309380 | 2.441163 | 3.101756 |
   | p1⊗p2 | 3 | .258795 | .532553 | .240263 | 1.894656 | 2.926309 |
   | p2⊗p2 | 4 | .224005 | .483500 | .206456 | 1.627585 | 2.742693 |
   (p1 support5 `K1+P4`; p2 support21 from `p2_fine_grid.json` first row at
   s=u1; both KKT at u1 with on-residual≤1.7e-16). These particular points pass
   TRMI by large margins. Floors: `lnθ/8=.1499077359`; `θ^{-n/8}` =
   .860787(n1), .740955(n2), .637805(n3), .548953(n4). p2 achieves the smallest
   Δ among these sampled points on n=2 (.224005); p1⊗p2 gives smallest sampled
   Δ on n=3 (.258795); p2⊗p2 on n=4 (.224005). **But the exact subgroup point H
   at n=3 has Δ=.09801<.1499077 and q_x=.74525>.637805, so the floors are false
   in general.** `scripts/05_u1_known_products.py`, `outputs/u1_known_products.json`.
4. **Face optimization samples (`scripts/03_u1_face_opt.py`).**
   - n=2: phase-5 sample (161 rows incl p2) min β=.206456, min Δ=.224005,
     max q_x=.695342. Phase-6 resampling: 350 unique LP vertices + 200 random
     convex mixes: min β=.234936, min Δ=.251620, max q_x=.672187; all
     `Δ≥.1499077`, `q_x≤.740955` (the random sample did not hit the p2 vertex;
     combined with known p2 the best remains .224005/.206456).
   - n=3: phase-5 sample 101 rows min β=.301279, min Δ=.301076; phase-6 120
     unique LP vertices + 150 mixes: min β=.281745, min Δ=.284648, max q_x=
     .508996; all `Δ≥.1499077`, `q_x≤.637805`. Known product p1⊗p2 improves
     min β to .240263 and min Δ to .258795 (still far above floors).
   `outputs/u1_face_opt_summary.json`, `u1_face_opt_n2_rows.json`,
   `u1_face_opt_n3_rows.json`, phase-5 `u1_face_scan.json`.
   Our sampling found no `u1`-face point with TRMI<1/8, but this was sampling
   error: the exact counterexample `H` (FINAL CORRECTION) violates TRMI and both
   floors. The all-n face-floor statement is therefore **false**, not merely
   unproved.
5. **Cheap global certification only (no long runs):** nothing new. Phase-5
   status quoted: K1 n=2 exact rational lower `.092765173` (gap `.000491897`,
   .52746% to candidate `143104/1534511`); brief tightened KKT-MILP 20 s gave
   B1a incumbent `.093257070168`, dual `.09276517`, gap `.0052747`; B2/B1b
   time-limit dual `.09276517`; no global certificate. n=3 p*, n=4 global open.
6. **All-KKT/SOSC TRMI/RENYI/RENYI-LP REFUTED over the closed window**
   (`p_H` at s=u1 and s=.6; on (u1,~.614] by w1) and the u1-face floors are
   **disproved** by `H`. The only remaining open target is **global-minimizer
   TRMI/RENYI on `(u1,3/5]`** (no all-n proof; no certified-global counterexample
   in the interior window; candidate global minimizers p*, S20 etc. pass; `p_H`
   is not global for s>u1).

## 1. KKT search details (`scripts/04_kkt_anneal.py`, `outputs/kkt_anneal.json`)

* **Annealing moves** on a valid KKT support: 70% swap one support/one outside,
  15% add an outside vertex, 15% remove a support vertex; each candidate solved
  by the exact linear KKT system (`W_SS p=m1, ∑p=1`), accepted only if
  `p>0` on support and off-support slack≥0; objective β; temperature schedule
  `T=0.02(1−it/trials)+1e−4`.
* Results: n=2 (6000 trials from S20) best β `.1636008143` (S20, supp20);
  n=3 (4000 trials from p*) best β `.1452883295` (p*, supp87); (5000 from S62)
  best β `.1272978422` (S62, supp62); (4000 from S65) best β `.1353232755`
  (supp65, improved from S65 .13718986). No β<.125.
* Random small supports: n=3 2500 random sets sizes 2–15, 0 feasible KKT;
  n=4 600 random sets sizes 2–10, 0 feasible KKT. (Feasibility requires
  `p>0` on support and `(Wp)_z≥m` for all off-support vertices; random supports
  fail positivity/singularity or coverage.)
* Exact rational KKT verification of the best n=3/n=2 supports was completed
  in phase 5 (`exact_kkt_verify.json`, read-only): S62 residual 0, p>0, slack>0;
  β=.12729784, RENYI(3/2)=1.00438962, LP margin .01176522; S65-search
  β=.13532328; p* β=.14528833; n=2 S20 β=.16360081. **However, the search missed the exact
  rational boundary KKT point `p_H` at n=3, support 49 (hyperplane H): at s=.6
  `m=179/6125`, `Wp=m` on H, off-support min `192/6125`, slack `13/6125`,
  β=.116944948<1/8, RENYI(3/2)=.90317<1, RENYI-LP fails; KKT+SOSC for all
  s∈[u1,.6]. So no "no KKT falsifier" claim is made.**

## 2. Independent-set (`Δ=0`) KKT barrier

Proof of the average condition: for S independent, `W_s(x,x)=1` and
`W_s(x,y)=0` for x≠y in S, so `W_SS=I` and uniform p gives m=1/k. KKT off
support: `(Wp)_y=(1/k)cov(y)≥m=1/k`, i.e. cov(y)≥1. Summing all y:
`∑_y cov(y)=k∑_y W_s(y,x)=k(1+2s)^n` (W row sum); on S cov=1 so
`∑_{y∉S}cov(y)=k((1+2s)^n−1)`. Hence `k((1+2s)^n−1)/(7^n−k)≥1`
⇔ `k(1+2s)^n≥7^n`. Table of k_min at s=u1 and s=.6:
n=1 3.317/3.182 vs α1=3; n=2 11.007/10.124 vs α2=10; n=3 36.517/32.213 vs
α3=33; n=4 121.152/102.495 vs α4=108. Only n=3 at s>.? (k=33 possible) and
n=4 (k=107,108 possible) survive the average test. n=3 k=33 all maximum codes
(W6_SP exhaustive 1016 orbits; min coverage 0.6<1). n=4 k=107/108 not resolved.
`outputs/indep_kkt_barrier.json`.

## 3. s=u1 face analysis

At s=u1, `W_{u1}=θ^{-1}J+R` (`R≽0,R1=0`), `W^{⊗n}=θ^{-n}J^{⊗n}+A_n`;
stationary `W^{⊗n}p=m1` iff `p∈ker A_n∩Δ=Argmin_n(u1)` (phase 5). All such p
are global minimizers. TRMI would follow from either floor:
`Δ_n≥lnθ/8=.1499077359` (since `I_q≤nlnθ`) or `q_x≤θ^{-n/8}` (since
`Δ≥−ln q_x/n`). The sampled points p1,p2/products/resampling satisfy both
(p2 min Δ=.224005 n=2, p1⊗p2 .258795 n=3, p2⊗p2 .224005 n=4; max q_x .695342
n=2, .532553 n=3, .766 n=1). **However, the exact-verified subgroup point
`H={x0+2x1+3x2=0}` (|H|=49, p=uniform 1/49, n=3,s=u1) is in
`ker R_3∩Δ=Argmin_3(u1)` and has Δ=.09801 < .1499077359, q_x=.74525 > .637805,
β=.09341109195 < 1/8, RENYI(3/2)=.718453 <1. Hence both floors and TRMI/RENYI
are FALSE at s=u1.** Our LP-vertex/convex sampling missed this subgroup vertex.
The remaining open problem is on `s>u1`.

## 4. Missing lemma / status

* **M1 (all-KKT TRMI on `s>u1`) — REFUTED:** `p_H` (support49) is boundary KKT
  with strict SOSC for all `s∈[u1,.6]`; at s=3/5 exact rational m=179/6125,
  off-slack 13/6125, β=.116944948<1/8, RENYI(3/2)=.90317<1, RENYI-LP fails;
  w1 extends the refutation to `(u1,~.614]`. All-KKT/SOSC TRMI/RENYI/RENYI-LP
  are false; any KKT-universal β cap is `≤.0934110919` over the closed window
  (or limit `.116944948` from open s>u1 boundary points).
* **M2 (u1 face floors) — REFUTED:** the exact point H at n=3,s=u1 has
  Δ=.09801<.1499077 and q_x=.74525>.637805, and violates TRMI (β=.09341109) and
  RENYI(3/2) (.718453). Therefore no all-n floor holds; the s=u1 endpoint is
  settled negatively for global-minimizer TRMI/RENYI.
* **M0 (global-minimizer TRMI/RENYI):** **refuted at s=u1** by the
  certified-global counterexample H. On `(u1,3/5]` it remains **the remaining
  open target**; `p_H` is NOT global for s>u1 (m_H=.02922449 > p*=.02843799 at
  s=.6), so it does not refute global-minimizer TRMI on the interior. No global
  certificate beyond K1 n=2 lower `.092765173`; candidate
  `m_2(3/5)=143104/1534511` not certified global; n=3 p*, n=4 global open.

## 5. Artifacts / reproduction

Run from this member directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

* `scripts/01_independent_kkt_search_n3.py` → search attempt + `outputs/indep_n3.log` (best deficit nonzero; killed early after analytic barrier)
* `scripts/02_indep_kkt_barrier.py` → `outputs/indep_kkt_barrier.json`
* `scripts/03_u1_face_opt.py` → `outputs/u1_face_opt_summary.json`, `u1_face_opt_n2_rows.json`, `u1_face_opt_n3_rows.json`, `.log`
* `scripts/04_kkt_anneal.py` → `outputs/kkt_anneal.json`, `.log`
* `scripts/05_u1_known_products.py` → `outputs/u1_known_products.json`

**Read-only inputs:** phase-5 member outputs (`u1_face_scan.json`,
`exact_kkt_verify.json`, `kkt_search.json`), phase-0 `p2_fine_grid.json`
(operation_c7_crash), phase-1 `n3_refine.json`, W6_C1 S62/S65 supports,
`search/upper/c7_cube_33_orbits.txt`, phase-6 brief and PHASE5_SYNTHESIS.
No writes outside this member dir; no pycache; no EOH work; no finite-only
Theta claim.
