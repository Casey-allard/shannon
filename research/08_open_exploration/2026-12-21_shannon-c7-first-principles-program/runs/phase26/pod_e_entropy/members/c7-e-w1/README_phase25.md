# c7-e-w1 — Phase 25: one-coordinate slices, face-membership defects, and slice `R_J`/`R2`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 25 (`task-144`) |
| Target | Normalized slices `p_a(z)=p(a,z)/w_a` at u1 for products/H/p2/S62/S65/p*/uniform; test `p_a∈P_{n−1}` via energy, KKT, Fourier bad zeros; H line-slice examples; p2 slices; slice `R_J/R2` |
| Status | **Product/uniform slices are face; all p2, p2², H, H×H, S62, S65, p*, S20 slices are NON-face.** H n3 slices are exact uniform affine lines with constant KKT residual `+.05200517` and **slice `R_J=R2=0`**; H×H slices have energy excess `.00142412`, KKT slack `+.00142412`, slice `R_J=.08125121`; p2 all7 slices nonface with energy excess `.14650–.37852`, some violate KKT on support, slice `R_J=0–.34957`. Naive slice-face induction fails at H; no proof; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior reports: [README_phase24.md](README_phase24.md),
[README_phase23.md](README_phase23.md), [README_phase22.md](README_phase22.md).
Natural logs. At u1 `P_m=ker R_m∩Δ={q: W_{u1}^{⊗m}q=θ^{-m}1}`;
face tests use `W p_a` vs `θ^{-(n−1)}1` for all states, on/off-support
residuals, and bad Fourier frequencies (coordinates all in `{0,1,2,5,6}`,
excluding zero) which must vanish. `p_a` is normalized by mass `w_a>0`.

---

## 0. Outcome in one screen

1. **90 ordinary first-coordinate slices + 7 factored H×H slices computed.**
   **34 face slices:** p1²→p1 (5/5), p1³→p1² (5/5), p1⁴→p1³ (5/5),
   p1⊗p2→p2 (5/5), uniform n3→uniform n2 (7/7), uniform n2→uniform n1
   (7/7); all have energy excess/maxbad/KKT residual ≤`3e−16`.
   p1 n1 has only trivial n=0 slices.
2. **56 ordinary +7 H×H slices are non-face:**
   - **p2** (7/7): support2–4, mass `[.1730,.1220,.1503,.1503,.1220,.1730,.1094]`;
     energy excess `.14650–.37852` (mean `m=θ^{-2}=.090852`), maxbad Fourier
     `.4881–.7717`, residual on support min `+.0900` down to `−.2334` (some
     slices fail KKT inequality); slice `R_J=0–.34957`, `R2=0–.36389`.
     Two slices (`a=1,4`) have `EC=1`, `R_J=R2=0` (point-mass suffix) yet are
     nonface.
   - **p2²** (7/7): energy excess `.01331–.03439`, maxbad same as p2 slices;
     slice `R_J=.23470–.58426`; at `a=1,4` slice `R_J=.2346965=R_J(p2)` (since
     suffix slice point mass × p2), still nonface.
   - **H u1 / H s=.6** (7/7 each): exact affine-line slices below; energy
     excess `.0520051706`, maxbad `1.0`, **slice `R_J=R2≈0`**.
   - **H×H** (7/7): factored slices `q_a⊗p_H`, support343, energy excess
     `.00142412485`, KKT residual constant `+.00142412485`, maxbad `1/49`,
     countbad2, **slice `R_J=R2=.0812512111`**; nonface.
   - **S62** (7/7): energy excess `.04137–.16417`, maxbad `.348–.721`,
     slice `R_J=.05313–.23893`, `R2=.07970–.29914`; on-support residual min
     `−.0898` to `+.0248` (some KKT violations).
   - **S65** (7/7): energy excess `.04087–.14034`, slice `R_J=.05347–.23225`,
     `R2=.07406–.29077`; nonface all.
   - **p*** (7/7): energy excess `.04204–.22761`, maxbad up to `.9744`,
     slice `R_J=.01836–.32992`; nonface all.
   - **S20 n2 s=.6** (7/7): energy excess `.15135–.47606`, slice
     `R_J=0–.44096`; nonface all.
3. **Exact H line-slice example:** with `H={x0+2x1+3x2=0}`, fixing `x0=a`
   gives the 7 points
   ```
   (x1,x2)=(3a+2t, t)  mod 7, t=0..6.
   ```
   Each H slice is uniform on this affine line, mass `w_a=1/7`. On the slice,
   `W2 q_a−θ^{-2}1 = +.052005170574916·1` (constant residual; energy
   `θ^{-2}+.0520051706`), maxbad Fourier `=1`, and `EC=[1,1]`, target0,
   **`R_J=R2=0`**. For `H2={x0+2x1+4x2=0}` the analogous line is
   `(x1,x2)=(3a+5t,t)`. Thus H's nonface slice has zero slice R_J despite
   strict positive KKT slack; the positive H total `.081251` must come from
   cross/amortized terms, so naive slice-face induction fails.
4. **H×H slice factorization:** first-coordinate slice is
   `q_a^{line}⊗p_H` (n2 line × n3 H). Energy
   `θ^{-5}+.00142412485`; `W5 p_a−θ^{-5}1=(W2q_a−θ^{-2}1)⊗θ^{-3}1`
   constant `+.00142412485`; R_J/R2 additive
   `0+.0812512111=.0812512111`; maxbad `=(1)·(1/49)=.02040816`, countbad2.
   Not in P5 (even though KKT inequality holds strictly).
5. **No induction/amortized proof obtained.** Face slices are exactly product/
   uniform type; the tight H slice and p2/p2²/S62 etc are nonface with
   quantifiable energy mismatch/KKT slack. H slice R_J=0 and H×H slice
   `.081251` show a naive `R_J(p)≥slice R_J+first-term` cannot be positive at H
   without compensation. No invalid support-`E L` used. No unconditional Theta
   claim; EOH out of scope.

---

## 1. Face-membership table and slice values

Artifacts: `outputs/slice_study.json`, `scripts/slice_study.py`.
`face` means `maxbad Fourier<1e−8` and `|energy−θ^{-(n−1)}|<1e−8` and
`max|Wp−θ^{-(n−1)}1|<1e−8`. Energy excess = `p_a·Wp_a−θ^{-(n−1)}`.

| parent | n | slices | faces | energy excess (nonface) | slice `R_J` | slice `R2` | maxbad Fourier |
|---|---:|---:|---:|---|---|---|---|
| p1 | 1 | trivial | — | — | — | — | — |
| p1² | 2 | 5 | 5 | ~0 | .20499990 | .20499990 | 1e−16 |
| p1³ | 3 | 5 | 5 | ~0 | .40999981 | .40999981 | 1e−16 |
| p1⁴ | 4 | 5 | 5 | ~0 | .61499971 | .61499971 | 1e−16 |
| p1⊗p2 | 3 | 5 | 5 | ~0 | .23469653 | .31146875 | 2e−16 |
| uniform n2 | 2 | 7 | 7 | 0 | .70359941 | .70359941 | 1e−16 |
| uniform n3 | 3 | 7 | 7 | ~0 | 1.40719882 | 1.40719882 | 3e−17 |
| **p2** | 2 | 7 | **0** | .14650–.37852 | 0–.34957 | 0–.36389 | .488–.772 |
| **p2²** | 4 | 7 | **0** | .01331–.03439 | .23470–.58426 | .31147–.67536 | .488–.772 |
| **H u1** | 3 | 7 | **0** | .05200517 | ≈0 | 0 | 1.0 |
| **H s=.6** | 3 | 7 | **0** | .05200517 | ≈0 | 0 | 1.0 |
| **H×H** | 6 | 7 | **0** | .00142412 | .08125121 | .08125121 | .020408 |
| **S62** | 3 | 7 | **0** | .04137–.16417 | .05313–.23893 | .07970–.29914 | .348–.721 |
| **S65** | 3 | 7 | **0** | .04087–.14034 | .05347–.23225 | .07406–.29077 | .342–.706 |
| **p*** | 3 | 7 | **0** | .04204–.22761 | .01836–.32992 | .02098–.40896 | .446–.974 |
| **S20 n2** | 2 | 7 | **0** | .15135–.47606 | 0–.44096 | 0–.44096 | .512–.901 |

All face rows satisfy `R_J=R2` up to rounding.)

### p2 slices (all7, exact distribution from `exact_p2_weights.json`)

| a | mass w_a | support | energy excess | on-support residual min | maxbad | `R_J` | `R2` | `EC` |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | .1730 | 3 | .146503 | +.0900 | .4881 | .162992 | .201209 | [.7505] |
| 1 | .1220 | 2 | .272329 | +.0066 | .6920 | 0 | 0 | [1.0] |
| 2 | .1503 | 4 | .167707 | −.2244 | .5617 | .051380 | .060820 | [.9107] |
| 3 | .1503 | 4 | .167707 | −.2244 | .5617 | .051380 | .060820 | [.9107] |
| 4 | .1220 | 2 | .272329 | +.0066 | .6920 | 0 | 0 | [1.0] |
| 5 | .1730 | 3 | .146503 | +.0900 | .4881 | .162992 | .201209 | [.7505] |
| 6 | .1094 | 3 | .378519 | −.2334 | .7717 | .349567 | .363890 | [.5722] |

Masses sum1. Every p2 slice is nonface; KKT residual `maxabs=.2878–.4232`
and on-support min negative for a=2,3,6 (KKT inequality itself fails).
`R_J(p2)=.23469653` is not recovered as a slice average.

### H line-slice examples (all7 identical up to affine translate)
`H u1`: for a=0, points `[(0,0),(2,1),(4,2),(6,3),(1,4),(3,5),(5,6)]`
(then x1→x1+3a for general a); mass1/7. `q_a` uniform on7 points:
`EC0=EC1=1`, target0, `R_J=R2=0`, energy `θ^{-2}+.052005170575`,
residual constant `+.052005170575`, maxbad Fourier1. KKT inequality holds
strictly (positive slack) but slice is not a minimizer/face point. H s=.6 uses
same `q_a` distributions (slice at own s=.6 also `R_J=0`), all nonface at u1.

### H×H slice (all7 identical distribution up to shift)
`q_a⊗p_H`: support343, mass1/7, energy `θ^{-5}+.00142412485046`,
KKT residual constant `+.00142412485046`, off/on same; maxbad `.0204081633`,
countbad2; `EC=[1,1,.587847,1,1]`, target `.4500370470`,
`R_J=R2=.0812512111`. This is factor `q_a` (n2 nonface line) × `p_H`
(face); still nonface in P5.

---

## 2. Slicing identities / induction status (w1 scope)

- For product/uniform parents, slices are face and slice `R_J` is additive
  with the remaining factor (verified p1², p1³,p1⁴,p1⊗p2, uniform).
- For nonface parents, slice `R_J/R2` alone is not a lower bound on parent
  contribution; e.g. H slice `R_J=0` while H total `.081251`; p2 slice average
  not equal to p2 `R_J`; H×H slice `.081251` while parent `.162502`.
- Quantified defects to be used by w2/w3 amortization:
  energy excess `ΔE_a`, on-support KKT slack (may be negative), off-support
  residual, bad Fourier mass, slice `R_J/R2`. H: `ΔE=.052005` constant with
  all KKT slack positive; p2: `ΔE=.1465–.3785` with KKT failures on a=2,3,6;
  S62 etc similar. No cancellation/amortized inequality proved here.
- No invalid support-`E L` used; slice support sizes reported only as
  combinatorial data, not as an entropy lower bound.
- Missing: a valid `Φ(p)`/slice compensation yielding `R_J(p)≥c n`
  inductively. Naive face induction fails at H; no counterexample to valid
  R_J positivity. No proof; no unconditional Theta claim.

---

## 3. Reproduction

From `runs/phase25/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-25 script:
- `slice_study.py` -> `outputs/slice_study.json`
Uses copied `exact_p2_weights.json`, `n2_minimizers.json`, `fast_rj.py`,
`bellman_lp.py`, `entropy_lib.py`. Copied Phase-0..24 scripts/outputs remain;
no pycache/network/installs/git; writes only this member directory.

---

## 4. Handoff to lead

- 90 ordinary slices: 34 face (p1 powers, p1⊗p2, uniform n2/n3 only);
  56 nonface (p2 7, p2² 7, H/Hdef14, S62/S65/p*21, S20 7).
  H×H 7 factored slices all nonface.
- H exact slices: affine lines `(3a+2t,t)`; energy excess constant
  `.052005170575`, KKT slack `+.05200517`, maxbad1, slice `R_J=R2=0`.
  H×H slice factor: energy excess `.00142412485`, KKT slack same, maxbad1/49,
  slice `R_J=R2=.08125121`.
- p2 all7 nonface: energy excess `.14650–.37852`, maxbad `.488–.772`,
  KKT on-support negative for a=2,3,6; slice `R_J=0–.34957`, R2 `0–.36389`.
- p2² all7 nonface: energy excess `.01331–.03439`, slice `R_J=.23470–.58426`.
- No slice-face induction/amortized proof; H is exact obstruction (zero slice
  R_J but positive KKT slack); no unconditional Theta claim.
