# c7-a-w3 Phase 4 — other nonconic upper bounds for the 49-vertex quotient Q_H

**Worker:** `c7-a-w3` (Pod A, algebraic); parent `c7-pod-a`; tree-6be26c8968d658d3; task-67.
**Write scope:** `runs/phase4/pod_a_algebraic/agents/c7-a-w3/`.

**Verdict (one paragraph).** No certified all-`n` multiplicative upper bound below
`theta(Q_H)=5.216754752740535` was found. `Q_H` is re-verified here (49 vertices,
26-regular, 637 edges, 539 non-edges, `alpha=4`, `omega=8`). **Box secant:**
`r_+(Q_H) >= alpha-1 = 3` is proved; numerical search finds **no** strict rank-3 or
rank-4 fit (best max non-edge dot `+0.217` and `+0.00225` respectively) and finds a
**rank-5** strict fit (`max non-edge dot = -0.05910`, explicit witness saved), so
`r_+(Q_H) ∈ [3,5]` and `Phi_box(Q_H)=1+r_+ = 6 > theta(Q_H)` at finite level.
Even a rank-4 fit would only be a finite-level beat because `1+r_+` is not
submultiplicative. **Haemers/fields/rings:** no fitting-matrix rank `<=5` found
over `F_p` (p=2,3,5,7,11,13,17): `I+cA` ranks are 49,30,43,35,43,37,43 (min 30 at
p=3); 60 random symmetric fittings per field give ranks >=46; Fourier support of
circulant fitting matrices is 49 over C; `Z/4`, `Z/8` Smith invariants of natural
matrices are all units (no drop). **Theta variants:** SDP `theta=5.21675475705`,
Schrijver `theta'=5.21675475770` (equal), fractional clique cover `49/8=6.125 >
theta`, `theta(\bar Q)=9.39281266`; no variant gives `<theta`. **Lower bounds:**
`Theta(Q_H) >= sqrt(21)=4.58257569495584` (from certified `alpha(Q_H^2)>=21`);
hence any universal upper bound must be `>=sqrt(21)`, and to refute theta-tightness
it would have to lie in `[4.5825757, 5.2167547)`.

---

## 0. Graph data (independent reconstruction, `scripts/qh_common_copy.py`)

`verts, A = adjacency_Q(B_LINES[0])` from the Pod-L helper (copied read-only):
49 vertices `Z7^2`, 26-regular, 637 edges, 539 non-edges (22 per vertex),
symmetric `A`, `alpha(Q_H)=4` (MILP), `omega(Q_H)=8`, adjacency eigenvalues
distinct rounded `[-6.4058,-2.3351,-2,-1.5157,-1.2470,-0.8291,0.4450,1.8019,2.7409,10.3448,26]`,
`theta(Q_H)=5.216754752740535` (exact known; SDP reproduced 5.216754757).

---

## 1. (a) PSD sign-rank / box secant `r_+(Q_H)`

Definition: `r_+(G)=min{rank X: X PSD, X_uu>0, X_uv<0 for all non-edges uv}`.
For an independent set `I` the principal submatrix has positive diagonal and
strictly negative off-diagonal (PSD M-matrix), so `rank X_II >= |I|-1`; hence
`r_+(Q_H) >= alpha(Q_H)-1 = 3`.

Numerical search (`scripts/qh_box_secant.py` + `scripts/qh_box_rank4_hunt.py`,
unit vectors `V∈R^{49×r}`, log-sum-exp on non-edge Gram entries, multi-start
L-BFGS-B, beta continuation 4→400; output `outputs/qh_box_secant.json`,
`outputs/qh_box_rank4_hunt.json`):

| r | best max non-edge dot | strict fit? | note |
|---:|---:|---|---|
| 3 | +0.2170 | no | 8 starts (first run); intensive 36 starts: +0.2170 |
| 4 | +0.00785 (8 starts), **+0.00225** (36 starts) | no | close to 0 but positive; no strict fit found |
| 5 | **−0.05910** | **yes** | explicit witness `outputs/qh_box_witness_rank5.npy` |
| 6 | −0.15880 | yes | — |
| 7 | −0.16059 | yes | — |
| 8 | −0.17024 | yes | — |
| 9 | −0.18804 | yes | — |

Rank-5 witness verification (`scripts/qh_lower_bounds.py`, output
`outputs/qh_lower_bounds.json`): shape 49×5, rank 5, diag dev 4.4e−16,
max non-edge dot −0.0590997, all 539 non-edge entries strictly negative.

**Status / honest interpretation.**
* `r_+(Q_H) <= 5` (numerical witness) and `r_+(Q_H) >= 3` (proved via alpha=4).
* `r_+(Q_H) <= 4` is NOT found; best rank-4 margin is positive (`+0.00225`), so
  rank-4 feasibility remains open (numerical non-finding, not an infeasibility
  certificate). If rank 4 were feasible, `Phi_box=1+r_+=5 < theta(Q_H)` would be a
  **finite-level** beat only.
* `Phi_box = 1+r_+` is **not submultiplicative** under strong product (Phase 0/1:
  `r_+(C7)=2` but `r_+(C7^2)>=9`). Therefore even a rank-4 fit for `Q_H` would
  not refute theta-tightness: it gives no all-`n` bound on `Theta(Q_H)`. In the
  present search `r_+=5` gives `Phi_box=6 > theta(Q_H)`, so there is not even a
  finite-level beat.

---

## 2. (b) Haemers / minrank over fields and rings

A fitting matrix over a field `F`: `M_ii != 0`, `M_ij=0` on non-edges; edges free.
`alpha(Q_H)=4 <= minrank_F(Q_H)`; one-shot minrank is finite-level only. To get an
all-`n` bound one needs fractional Haemers `H_f(Q)` (d-representations, rank/d)
or a multiplicative closure; no `H_f(Q_H)<theta(Q_H)` was found.

`scripts/qh_algebra_screen.py`, output `outputs/qh_algebra_screen.json`:

* **Fields `F_p`, natural fitting family `I+cA`** (c∈F_p) — minimum rank:
  p=2: 49; p=3: **30** (c=1); p=5: 43 (c=3); p=7: 35 (c=4); p=11: 43 (c=6);
  p=13: 37 (c=4); p=17: 43 (c=9). No low rank.
* **Random symmetric fitting matrices** (diagonal 1, iid edge entries in F_p):
  60 samples each; minimum ranks 46 (p=2), 47 (p=3), 47 (p=5), 48 (p=7);
  histograms dominated by 48/49. No rank <=5.
* **Translation-invariant matrices over C (Fourier diagonalisation on Z7²):**
  a circulant fitting matrix is convolution by `f` supported on `{0}∪S0`;
  rank over C = number of nonzero Fourier coefficients. 2000 random symmetric
  `f` on the 13 ±-pairs all have Fourier support 49 (full). The 10 stabilizer
  relation-orbit indicators also have Fourier support 49. No rank reduction.
* **Gaussian integers `Z[i]`:** a PID with fraction field `Q(i)`; rank over
  `Z[i]` equals rank over `Q(i)` = rank over `C`; rank over `Q(i)` of `I+cA`
  is 49 (eigenvalue −1/c not attained in the spectrum? direct: all natural
  matrices tested have full rank; `I+A` and `I−A` invertible over C), circulant
  ranks as above.
* **Rings `Z/4`, `Z/8`, `Z/6`:** local Smith invariants of `I+A, I−A, I+2A, 3I+A`
  over `Z/8` (p=2, k=3): all 49 invariant factors have p-adic exponent 0 (all
  units), since rank mod 2 is 49; over `Z/3` free ranks equal the F3 ranks
  (e.g. `I+A`: 30). `Z/6 ≅ Z/2×Z/3`: ranks pair (49, ...) from the same data.
  No rank drop. (Caveat: rank over rings with zero divisors is not generally a
  valid multiplicative Haemers bound; reported as an exploratory negative.)
* **Noncommutative/group-algebra `F_p[Z7²]`:** translation-invariant matrices
  above are exactly multiplication in the group algebra; for p≠7 Fourier
  diagonalisation applies, for p=7 the algebra is local (nonsemisimple) and
  direct rank computation of `I+cA` gave min 35 (c=4); no `<=5`.
* **Fractional Haemers `H_f(Q_H)`:** not computed exactly. Any valid bound
  must satisfy `H_f(Q_H)>=Theta(Q_H)>=sqrt(21)`; prior Phase-2/3 probes found no
  fitting rank <=5. Finding a d-representation with `rank/d < theta(Q_H)` would
  be an all-n refutation; none found here.

---

## 3. (c) Lovász theta variants (exact/numerical)

`scripts/qh_theta_variants.py`, output `outputs/qh_theta_variants.json`
(CLARABEL, 49×49 SDPs):

| invariant | value | status vs theta(Q_H)=5.2167547527 |
|---|---:|---|
| Lovász theta SDP | 5.21675475705 | equals theta (optimum) |
| Schrijver theta' (X_ij≥0 on non-edges) | 5.21675475770 | equals theta (no gap) |
| theta(\bar Q_H) SDP | 9.39281265592 | reference |
| fractional clique cover | 49/8 = 6.125 | > theta (weak) |
| alpha(Q_H) | 4 | ≤ theta |
| omega(Q_H)=8, | 8 | ≥ |

* `theta'` adds only `X_ij≥0` on non-edges; SDP optimum is unchanged to 7e−10.
* Fractional clique cover = `n/omega = 49/8 = 6.125 > theta(Q_H)`.
* Weighted theta: vertex-transitive uniform weighting reproduces theta; non-uniform
  weighting is not a multiplicative all-n bound.
* CVZ quantum functionals / projective rank: known to be `>= theta` (for
  vertex-transitive graphs the standard spectral points `theta`, `bar-chi_f`,
  `xi_f` are `>=theta`; none below theta).
* Analytic rank / slice / partition rank on fitting tensors: not computed for
  `Q_H`; any such rank bound is finite-level only without an all-n tensor-power
  lift (and the all-field fractional-Haemers floor already sits at `>=sqrt(21)`;
  no candidate `<theta` was identified).
* Graph entropy: generic entropy-type upper bounds are not known to be
  multiplicative below `theta` here; no value <theta was found/claimed.

No variant produced a bound `< theta(Q_H)` with all-`n` multiplicativity.

---

## 4. (d) Lower bounds on any universal upper bound

`scripts/qh_lower_bounds.py`, output `outputs/qh_lower_bounds.json`:

* `alpha(Q_H)=4` (MILP), `omega(Q_H)=8` (MILP).
* Certified `alpha(Q_H^2) in [21,23]` (Phase 3: explicit 21-set, upper 23 via
  maximal-clique integer LP); `alpha(Q_H^3) >= 84`. Therefore
  `Theta(Q_H) >= sqrt(21) = 4.58257569495584` (since multiplier/iteration:
  `Theta(Q_H)^2 >= alpha(Q_H^2) >= 21`).
* Consequently **any valid universal upper bound `F` (normalized, monotone,
  submultiplicative) must satisfy `F(Q_H) >= Theta(Q_H) >= sqrt(21)`**. To
  refute theta-tightness one needs `F(Q_H) < theta(Q_H)=5.2167547527`, hence
  `F(Q_H) ∈ [4.5825757, 5.2167547)`. No such certified `F` was found.
* Equivalent conditional statement (Phase 3): `Theta(Q_H)=theta(Q_H) ⇒
  Theta(C7)=theta(C7)`; a strict multiplicative bound below theta(Q_H) would
  refute the quotient equality route. None obtained.
* `theta(Q_H)` itself cannot be lowered by `alpha`, `omega`, fractional clique
  cover (6.125), theta', or the box-secant at its found rank (6).

---

## 5. Status table

| candidate | value/status for Q_H | all-n multiplicative? | below theta? |
|---|---|---|---|
| box secant `r_+` | proved lower 3; numerical witness rank 5; rank 3,4 no strict fit found | NO (`1+r_+` not submultiplicative) | no (`Phi_box=6`) |
| field Haemers ranks | min observed 30 (`I+A` over F3); no fitting rank ≤5 | NO (one-shot); fractional H_f open | no |
| Fourier/circulant rank | 49 over C | NO (one-shot) | no |
| ring ranks Z/4,Z/8,Z/6,Z[i] | full / no drop | NO (ring rank not valid multiplicative bound) | no |
| Lovász theta | 5.21675475705 | YES (theta) | equals theta |
| Schrijver theta' | 5.21675475770 | YES | equals theta |
| fractional clique cover | 6.125 | YES (classical) | no |
| quantum/projective/etc | ≥theta | (where valid) | no |
| slice/partition/analytic rank | not computed; finite-level only | NO without lift | no |
| **Theta(Q_H) bracket** | **[sqrt(21)=4.5825757, theta=5.2167547]** | — | — |

---

## 6. Reproduce / artifacts

```
cd scripts
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error qh_box_secant.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error qh_box_rank4_hunt.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error qh_algebra_screen.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error qh_theta_variants.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error qh_lower_bounds.py
```

Artifacts: `outputs/qh_box_secant.json`, `outputs/qh_box_rank4_hunt.json`,
`outputs/qh_box_witness_rank5.npy`,
`outputs/qh_algebra_screen.json`, `outputs/qh_theta_variants.json`,
`outputs/qh_lower_bounds.json`, and corresponding `*.run.log`.
No finite-level number is claimed as a Theta bound or as a refutation of
theta-tightness of Q_H.
