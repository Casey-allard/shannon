# Phase 7 / Pod S / c7-s-w2 — weak TRMI(beta) proof attempt

**Write scope:** this directory only (`runs/phase7/pod_s_spectral/w2_beta_proof/`).
No git/installs/pycache/other-pod writes.

## Outcome

No full proof of a uniform positive beta on `[u1,3/5]` for all global minimizers is
obtained.  We proved the reductions, verified beta=1/16 on all known global candidates,
and **proved beta=1/16 for the u1 uniform-subgroup-code minimizer class** (using the
lead/w1 Alon–Füredi hit-property rate bound).  The exact remaining lemma is isolated:
a uniform entropy gap for non-uniform u1-face points and s>u1 global minimizers.

## Rigorous reductions (proved)

Let `p` be a global minimizer of `p^T W_s^{tensor n} p`, `m=p^T W p`, `L=-log m`,
`H=H(p)`, `nDelta=H-L`, `I_q=n Lambda log s - log m`.  Then:

1. `m >= m_n(u1)=theta^{-n}` for `s>=u1`, hence `L <= n log theta`.
2. KKT: `Wp >= m 1`, equality on support; `W_xx=1`, `W_xy>=0` ⇒ `p_x <= m` for every
   atom (`p_max <= m`).
3. `m = sum p_x^2 + 2 sum_{x<y} W_xy p_x p_y >= sum p_x^2` ⇒
   `H(p) >= H_2(p) = -log sum p_x^2 >= L`.
4. `I_q = n Lambda log s - log m <= L` because `s<=1, Lambda>=0`; also `I_q <= H(p)`
   (mutual information ≤ marginal entropy).
5. Therefore `R := nDelta/I_q >= (H-L)/L = H/L - 1`.
6. **Sufficient entropy-gap lemma:** if `H(p) >= (1+beta)L` for all global minimizers
   on the window, then `R >= beta` and TRMI(beta) holds.  For beta=1/16 sufficient:
   `H(p) >= (17/16)L` (equivalently `p_max <= m^{17/16}` would also suffice).

All inequalities were verified numerically on the known candidates:
`p_H` at u1 ratio `.093411`, `p_H` at s=.6 `.116945`, `p*` s=.6 `.145288`,
uniform n=1 `.839410` (`outputs/01_candidates.json`), all `>1/16` and the first three
`<1/8`.

## Proved subcase: u1 uniform-subgroup-code minimizers

For `p` uniform on `H=K^perp` at u1, the lead/w1 Alon–Füredi bound
`P(m)=prod_j((m·g_j)^2-9)`, degree `2n`, vanishing on `F7^k\\{0}`, `P(0)!=0 ⇒ 2n>=6k`
gives `dim K = k <= n/3`, hence `|H| >= 7^{2n/3}`.  Thus
`H = log|H| >= (2/3)n log7`, while `L <= n log theta`, so

```
R >= [(2/3) ln7 - ln theta]/ln theta = 0.08172655709... > 1/16 = 0.0625.
```

Direct sums `K=span(1,2,3)` give the actual attained ratio `.09341109195`
(consistent with the lower bound).  This proves beta=1/16 on the uniform-code class.

## Exact missing lemma (open)

> **Entropy gap lemma.** There is a uniform `c>0` such that for all `n`, all
> `s in [u1,3/5]`, and every global minimizer `p` of `p^T W_s^{tensor n} p`,
> `H(p) >= (1+c) L(p)`.  For beta=1/16, `c=1/16` suffices.

The uniform-code u1 class is proved (above).  Not proved: non-uniform points of the u1
face `ker R_n ∩ Delta`, and global minimizers for `s>u1`.  No global-minimizer
counterexample to beta=1/16 (or even beta≈.0934) was found; the only known ratio below
1/16 (`.0607-.0616`) occurs at n=2 crystals at `s=.70-.95`, outside the assigned window.

## Files

- `scripts/01_candidates.py` — candidate ratios and inequality checks.
- `scripts/02_reduction.py` — rigorous reduction formulas and missing lemma statement.
- `outputs/01_candidates.json`, `outputs/02_reduction.json`.

```bash
cd runs/phase7/pod_s_spectral/w2_beta_proof
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_candidates.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_reduction.py
```
