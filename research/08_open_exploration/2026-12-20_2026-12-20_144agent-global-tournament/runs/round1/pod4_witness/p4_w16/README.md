# p4_w16 — Extreme `b=1` vs `b>=2` Parseval Share Independent Sets in `C_7^{box 4}` and `C_7^{box 5}`

**Status:** Mixed — see epistemic table below (`numerical` overall in `submission.json`; `is_candidate: false`, `gate_passed: false`).  
**Closest obstruction buckets:** **9** (Fourier hypercontractivity & `N(e)^{tensor d}` saddle), **18** (Multi-mode Bohr-set dichotomy), **21** (Pure `g`-Parseval water-filling). No closed upper-bound bucket is re-proposed (not an SDP, Hilbert norm, Haemers rank, RLT-2/Shor LP, or scalar 3-tensor functor).

## 1. Conventions (matching `MASTER_OBSTRUCTION_MAP` / `exp111`)
- Graph: `C_7^{boxtimes d}` on `Z_7^d`; distinct `u, v` conflict iff `u_j - v_j in {-1, 0, 1} (mod 7)` for all `j`.
- Frequency weight: `b(chi) = #{j : chi_j in {3, 4}}`.
- `B_0 = {chi : b(chi) = 0} = {0, +/-1, +/-2}^d` (Lovasz theta support plus DC).
- Primary share (`non-DC`, matching the map's `24.2%` at `d=7, M=3686`):
  `s_b = E_b / E_nonDC`, where `E_nonDC = sum_{chi != 0} |xhat(chi)|^2 = 7^d M - M^2`.
- Secondary share (conditioned on `B_{>=1}`): `t_b = E_b / E_{>=1}`.
- Every witness is verified for: (1) uniqueness and range, (2) exact `2^d`-cube disjointness (`0` conflicts), (3) direct all-pairs conflict check (`0` edges, all `M <= 367`), (4) `np.fft.fftn` + Parseval residual `< 6e-14`, and (5) direct DFT spot check `< 8e-14`.

## 2. Headline Extremes (Verified `0` Conflicts + Exact FFT)

| Dim / Regime | `min s_1` (push `b=1 -> 0`) | `max s_{>=2}` (push `b>=2 -> 1`) | `max s_1` (push `b=1 -> 1`) | Baseline |
|---|---|---|---|---|
| **`d=4` overall** | `I_odd(4)` (`M=40`): **`s_1=0.145504`**, `s_0=0.517050`, `s_{>=2}=0.337446` (`t_1=0.301282`) | `I_1^4` (`M=81`): **`s_{>=2}=0.681220`**, `s_0=0.040262`, `s_1=0.278518` (`t_1=0.290202`) | `d4_M63_max_s1` (`M=63`): **`s_1=0.780964`**, `s_0=0.078552`, `s_{>=2}=0.140484` (`t_1=0.847540`) | Flat `M=1`: `s_1=0.416667`, `s_{>=2}=0.323333`; Record `M=108`: `s_1=0.6372`, `s_{>=2}=0.2903` |
| **`d=4`, `M=81`** | `0.278518` (`I_1^4`) | `0.681220` (`I_1^4`) | `0.755727` (`d4_M81_max_s1`) | **47.7 pp** `s_1` swing at fixed `M=81` |
| **`d=4`, `M=100`** | `0.377240` (`d4_M100_min_s1`) | `0.585870` (`I_2^2`) | `0.676902` (`d4_M100_max_s1`) | **30.0 pp** `s_1` swing at `M=100` (`3.1623/dim`) |
| **`d=4`, `M=108`** | `0.629881` | `0.296384` | `0.639756` | Record jammed under 1-swap |
| **`d=5` overall** | `I_even(5)` (`M=121`): **`s_1=0.101015`**, `s_0=0.501251`, `s_{>=2}=0.397734` (`t_1=0.202537`) | `I_1^5` (`M=243`): **`s_{>=2}=0.799200`**, `s_0=0.023594`, `s_1=0.177206` (`t_1=0.181488`) | `d5_M147_max_s1` (`M=147`): **`s_1=0.678549`**, `s_0=0.057845`, `s_{>=2}=0.263606` (`t_1=0.720209`) | Flat `M=1`: `s_1=0.371891`, `s_{>=2}=0.442223`; Record `M=367`: `s_1=0.5327`, `s_{>=2}=0.4067` |
| **`d=5`, `M=243`** | `0.177206` (`I_1^5`) | `0.799200` (`I_1^5`) | `0.655377` (`d5_M243_max_s1`) | **47.8 pp** `s_1` swing at fixed `M=243` |
| **`d=5`, `M=300`** | `0.228926` (`I_2^2 x I_1`) | `0.750274` (`I_2^2 x I_1`) | `0.547064` (`d5_M300_max_s1`) | **31.8 pp** `s_1` swing at `M=300` (`3.1291/dim`) |
| **`d=5`, `M=367`** | `0.532723` | `0.406692` | `0.533126` | Record jammed under 1-swap |

## 3. Exact Theorems & Closed-Form Counterexample Families

### Proved (written proof)
1. **Divisibility necessary condition for `s_1(I) = 0`:** Because 7 is prime, `Phi_7(z) = 1 + z + ... + z^6` is irreducible over `Q`. Hence for any `{0,1}`-indicator `x` and `chi != 0`, `xhat(chi) = 0` iff all 7 residue counts `c_r = |{v in I : chi.v = r mod 7}|` are equal. Thus `s_1(I) = 0` requires `7 | |I|` and exact equidistribution mod 7 along every `chi in B_1`.
2. **No 1D independent subgroup has `s_1 = 0` (all `d >= 1`):** For `H = <v>` independent with support `S`: `|S| >= 2`; if `|S| = 2`, independence forces `v_b != +/- v_a`, so `(x_a, x_b) = (3, -3 v_a v_b^{-1})` lies in `B_1 cap H^perp`; if `|S| >= 3`, setting `x_a = 3` and applying Cauchy-Davenport to `sum_{k in S\{a}} v_k {0, +/-1, +/-2}` (size `>= min(7, 5+5-1) = 7`) yields `x in B_1 cap H^perp`.
3. **Closed-form parity family `I_even(d), I_odd(d)`:** Inside `{0, 2, 5}^d` (`= {-2, 0, 2}^d mod 7`, where every subset is automatically conflict-free), take Hamming-weight parity `0` or `1`. Its indicator is `(f_+^{otimes d} +/- f_-^{otimes d}) / 2` with `f_+ = delta_0 + delta_2 + delta_5` and `f_- = delta_0 - delta_2 - delta_5`, of size `M = (3^d +/- (-1)^d) / 2`. Because `q_1^- = 0.005809` (0.58% of `f_-` energy in `{+/-3}`!), `s_1` drops to `0.145504` (`d=4`), `0.101015` (`d=5`), `0.071094` (`d=6`), `0.052497` (`d=7`), `0.034148` (`d=10`), before `f_-^{otimes d}`'s own migration slowly lifts `s_1` (`0.052025` at `d=20`) and sends it back to `0` as `d -> infinity`.
4. **Closed-form product family `I_1^d = {0, 2, 4}^d` (`M = 3^d`):** Since `q_1^+ = 0.480849` and `q_0^+ = 0.519151`, `s_1(I_1^d)` decays monotonically (`0.278518` at `d=4`, `0.177206` at `d=5`, `0.109478` at `d=6`, `0.066073` at `d=7`, `0.013175` at `d=10`, `0.000037` at `d=20`) while `s_{>=2}(I_1^d) -> 1`.

### Computer-assisted (exact arithmetic)
- **No independent subgroup `H <= F_7^d` of ANY dimension has `s_1(H) = 0` for `d = 4, 5`:** Exhaustive enumeration of all `B_1`-avoiding projective lines (`84` in `d=4`, `676` in `d=5`), 2D dual subspaces (`12` in `d=4`, `140` in `d=5`), and 3D dual subspaces (`0` in both `d=4` and `d=5`) finds `0` independent orthogonal complements. Codim-1 subgroups (`M = 7^{d-1}`) exceed `vartheta(C_7)^d`.

### Numerical / What Was Not Achieved
- The SA/1-swap `max s_1` values (`0.780964` at `d=4`, `0.678549` at `d=5`) and `min s_1` values outside exact algebraic families are heuristic lower/upper extremes from 1-swap simulated annealing using the exact FFT-gradient identity `Delta E_S(u -> v) = 2(g_S[v] - g_S[u] + |S| - K_S[v - u])`.
- **Killed naive hypothesis:** Record-size codes (`d=4 M=108`, `d=5 M=367`) cannot be moved substantially by 1-swaps alone (`s_1` moves `< 0.01`), so this study does **not** settle whether `s_1` can approach `0` or `1` at `M = alpha(C_7^{box d})` (only up to `M = 100` in `d=4` and `M = 300` in `d=5`, where 30–48 pp swings already occur).
- **Important distinction (`min s_1` vs `max s_{>=2}`):** Pushing `s_1 -> 0` globally dumps `~50%` of non-DC mass into `B_0 \ {0}` (`I_odd(4)`, `I_even(5)`), whereas maximizing `s_{>=2}` drives `s_0 -> 0` and concentrates mass in `B_{>=2}` (`I_1^4`, `I_1^5`, `I_2^2`, `I_2^2 x I_1`).

## 4. Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
Runtime: `~44s`. Outputs: [`output.json`](output.json) and [`witnesses.json`](witnesses.json) (every reported vertex set, all independently re-verified for 0 pairwise conflicts and Parseval error `< 1e-10`).
