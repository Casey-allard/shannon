# c7-e-w1 — Phase 27: n=6 hitting-plane crystal; exact values and `R_full<0`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 27 (`task-149`) |
| Target | Enumerate K/K⊥; verify hitting `{3,4}`, `K∩D6={0}`, P6 membership/KKT/Fourier; compute `E[a],C_full,R_full,R_J,R2,R_phi,H−L` for p=uniform K⊥ |
| Status | **Verified exactly/numerically to lead values.** `|K|=49`, every nonzero k hits `{3,4}`, `K∩D6=K∩{0,±1}^6={0}`; `K⊥` size2401; p=uniform K⊥ has Fourier support exactly K, `W^{⊗6}p=θ^{-6}1` (residual `7.6e−19`), energy `θ^{-6}`, KKT equality all states. Values: `E[a]=2.012287188991`, `C_full=.326405868418`, **`R_full=−.065347000819<0`**, `R_J=.105648766899`, `R2=.190253473025`, `R_phi=.328820050559`, `H−L=.588069270740`. `R_full` fails only; `R_J,R2,R_phi,H−L` positive. No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior reports: [README_phase26.md](README_phase26.md),
[README_phase25.md](README_phase25.md).

---

## 0. Outcome in one screen

1. **K verified:** basis `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`; 49 elements.
   Every nonzero element has at least one coordinate in `{3,4}` (hitting).
   `K∩{0,±1,±2}^6 = K∩{0,±1}^6 = {0}`; hence `K⊂A6` (u1 zero-mode union)
   and `K∩D6={0}`.
2. **K⊥ enumerated exactly:** size `7^4=2401`, orthogonal to v1,v2; first/last
   coordinate marginals each uniform (343 points per a=0..6). p uniform on
   K⊥. Row supports: all 2401 rows have **13** compatible neighbours in K⊥.
3. **P6 membership:** Fourier transform of p is supported **exactly on K**
   (49 frequencies, no off-support mass). `Wp−θ^{-6}1` maxabs `7.59e−19`
   (all 49 support states and off-support); energy `pᵀWp=θ^{-6}=.000749899526`;
   `m` equal; KKT equality everywhere, energy excess ≈0. p is an exact u1 P6
   minimizer/face crystal.
4. **Values (double precision, matching lead):**
   ```
   E[a]      = 2.0122871889906295
   target    = E[a] ln(1/u1) = 1.1849606776498676
   C_full    = .3264058684182974
   R_full    = -.06534700081878309   < 0
   R_J       = .10564876689935088
   R2        = .1902534730254115
   R_phi     = .32882005055850283
   EH        = 1.7730299483899405
   Ephi      = 1.5137807282083704
   H-L       = .5880692707400730
   ```
   Hierarchy confirmed: `R_J<R2<R_phi<H−L`; `R_full` is **negative**, but
   `R_full` was only a lower-bound relaxation and its failure does not touch
   the actual positive gap `.58806927074`. Lead `R_phi≈.32882` confirmed
   (`.328820050559`).
   `EH−target=.58806927074` equals `ln2401−6lnθ=.58806927074` (the brief's
   printed `≈4.47989` is not the value of this expression; actual is
   `.58806927074`). `H(p)=ln2401`; all values in own-s u1 convention.
5. **Level collision structure:** prefix-node counts by level
   `[2401,7203,16807,26411,31213,31213]`; `E C_i` levels
   `[.494144235971,.826584903129,.728297466966,.924794924653,1,1]`;
   `E φ(C_i)` levels `[.725259719345,.253585173595,.428182141758,
   .106753693510,0,0]`. Levels i=5,6 are deterministic C=1 (last two
   coordinates); all positivity comes from first four levels. Slice sizes
   first/last coordinate all343 each.
6. **Interpretation:** this is a valid hitting-plane crystal with negative
   `R_full`, so the `R_full≤H−L` lower-bound relaxation is strictly too weak
   here (actual H−L positive `.58807`); R_J/R2/R_phi remain positive. No
   counterexample to the entropy gap or corridor.

---

## 1. Verification details

Artifacts: `outputs/hitting_crystal.json`, `scripts/hitting_crystal.py`.

- Algebraic K enumeration: `a,b∈F7`, coordinates mod7; hitting checked every
  nonzero vector. K∩D6 enumerated explicitly (D6={0,±1,±2}^6, 5^6=15625
  vectors); intersection size1 (zero). Short set `{0,±1}^6` intersection also
  size1.
- K⊥ solved from `v1·y=v2·y=0` by free `y0..y3` and exact mod7 solve for
  `y4,y5`; all 2401 orthogonality checks pass.
- Fourier: 6D `fftn` of p; 49 nonzero frequencies exactly K, zero elsewhere.
  `Wp` via Fourier multipliers `∏(1+2u cos(2πk_i/7))`: only zero frequency
  survives on K (every nonzero K has a coordinate3/4 zero multiplier);
  constant `θ^{-6}`; direct max residual `7.59e−19`.
- Row pairs from offsets `{0,±1}^6`; each row has 13 y; row sums equal
  `2401θ^{-6}` to `1.3e−15`; normalized q row probabilities sum1.
- Exact prefix tree over rows: EC, E[-lnC], EH, Ephi at all levels; `phi(C)`
  from `phi_collision.py` (minimum 7-symbol entropy at collision C).
  `E[a]` and `C_full` accumulated from row K=W/S; target from E[a].

---

## 2. Status / missing

**Verified:** K hitting/A6/D6, K⊥ size2401, Fourier support K, P6
membership/KKT/energy θ^-6, all six values above; R_full negative
`-.065347` while `R_J,R2,R_phi`, actual H−L positive; levels/i=5,6
deterministic. No counterexample to H−L; R_full relaxation fails.

**Open:** scan of all n6 hitting planes / n9 analogues and whether any
R_J/R2/R_phi≤0 exists (not done in this w1 deliverable); global uniform
positivity proof unrelated; no unconditional Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase27/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/hitting_crystal.py
```
New script `scripts/hitting_crystal.py` -> `outputs/hitting_crystal.json`.
Copied Phase-0..26 scripts/outputs remain; no pycache/network/installs/git;
writes only this member directory.

---

## 4. Handoff to lead

- K verified hitting{3,4}, K∩D6={0}, K⊥2401; p uniform K⊥ exact P6:
  Fourier support K, Wp=θ^{-6}1 (resid7.6e−19), energy θ^-6, KKT equality.
- Lead values reproduced: Ea `2.012287188991`, Cfull `.326405868418`,
  **Rfull `−.065347000819`**, RJ `.105648766899`, R2 `.190253473025`,
  Rphi `.328820050559`, H−L `.588069270740` (=ln2401−6lnθ; not 4.47989).
- EC `[.494144,.826585,.728297,.924795,1,1]`; Ephi
  `[.725260,.253585,.428182,.106754,0,0]`; rows all13; nodes
  `[2401,7203,16807,26411,31213,31213]`.
- R_full negative only; R_J/R2/Rphi/H−L positive; corridor unchanged; no
  unconditional Theta claim.
