# Red-Team Phase C Surgical Obstruction Diagnosis — Track Fourier (Gen 17)

**Audited Report:** [`gen17/fourier/gen17_fourier_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/fourier/gen17_fourier_report.md) (`#265`)  
**Independent Verification Script:** [`gen17/redteam/audit_gen17_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/redteam/audit_gen17_fourier_a.py) (`12s`, single-threaded, `prlimit --as=2147483648`, `-u -W error`, **exit `0`**, zero warnings).

---

## 1. Verdict Summary

| Claim | Status | Key Independent Verification |
|---|---|---|
| **Thm G50(a)** (Zero-search Lee–Delsarte LP Universal `(15, 5)` Triangle Theorem) | **PASS + BUG FIX THAT *STRENGTHENS* THE BOUND!** | Caught missing cyclic-orbit constraint in `verify_gen17_fourier.py` L135 (`if j < j2` dropped `t_3` in half of all 3-element $\mathbb{F}_7^\times$-scaling orbits!). Full orbit collapse + row scaling + **strict zero-tolerance dual LP certificate** strengthens `(12, 4)` non-AF from `1.867379 -> 1.932566` (`AF: 1.953125`) and `(15, 5)` non-AF from `2.151973 -> 2.156774 > 2` (`AF: 2.165376 > 2`, primal == dual to `<1e-6`)! |
| **Thm G50(b)–(c)** (`(12, 4)` escape census, `AF12_minEc` zero-LP `min(h_0)` drop, `U9_tf` EF extension census) | **PASS (VERIFIED)** | Independent 8D `rfftn` on `AF12_minEc` confirms `|E|=220, d_1=5, d_edge=5, t_edge=1`, `min(h_0) = +0.254912` (`G42(c)` base `3.259473`), AND full 8D `rfftn` Lovász LP (`7^8` freqs, `8.0s`) confirms exact **`base = 3.203992`** (`min_ev = -3.26e-14`)! |
| **Thm G51(a)–(c)** (LANDMARK TIER 2: Minimax correlation floor `0.07941680` + complete $2k$-fold sumset kill of 100% of unaligned `G13-F2(a)` ghosts + Near-Lovász dichotomy) | **PASS WITH 2 MINOR RIGOR POLISHES** | Exact trig identity `diff=0.00e+00`; all 4 benchmark margins match (`G14 m=4: +0.00656, m=7: +0.09814, p*: +0.003042, z3: +0.015336, 96 m=39: +0.06975`); dense `50x50` wedge sweep confirms **`0 / 793` survivors** (`min_gap = +0.002193`); independent finite-`n=20` fixed-type without-replacement MC confirms `m=4` on `(0.75, 0.05, 0.20)` (`MC = 0.2005` vs saddle `0.2053 < 4*R_need = 0.2119`)! Two minor polishes noted below. |
| **Thm G52(a)–(c)** (All-order $A=H(\{0,1\}^n)$ central moments, $g_{\pi/7}$ algebra, one-sided kernel barrier & $C_5^{\boxtimes 2m}$ gate) | **PASS (VERIFIED)** | `M_2..M_4` & `(1,1),(2,0),(3,0),(2,2)` exact `<1e-12` on `EF(5,2)`, `kern1 = 81.47%`; $C_5^{\boxtimes 2m}$ gate (`0` active duals, all laws `<1e-13`, `a2(C_5) = -phi < 0`) exact. |

---

## 2. Surgical Bug Catch & Polishes

### Catch 1 (Coding Bug in `verify_gen17_fourier.py` L135 — Fixing It *Strengthens* `Thm G50(a)`!)
- **Exact Collapse Point (`verify_gen17_fourier.py`, line 135):**
  `for j in range(1, T): j2 = t_idx[(n2, n3, n1)]; if j < j2: ...`
- **Root Mechanism:**
  Whenever a 3-element $\mathbb{F}_7^\times$-scaling orbit $t_1 \to t_2 \to t_3 \to t_1$ has index ordering $t_1 < t_3 < t_2$ (which holds for **half** of all non-symmetric 3-orbits, e.g. `(0, 2, 1) -> (2, 1, 0) -> (1, 0, 2)`), `j < j2` triggers ONLY at `j = t_1` (`A(t_1) = A(t_2)`) and skips BOTH `t_2 -> t_3` (`t_2 > t_3`) and `t_3 -> t_1` (`t_3 > t_1`), leaving $A(t_3)$ completely decoupled!
- **Patch:** Collapse all 3-element cyclic orbits into a single variable $x_o = |o|\cdot a_o$ (or enforce `t_j == t_min_of_orbit` for all $j \neq \min(o)$) AND row-scale `A_ub` by `max(|K_row|)` to extract a **strict zero-tolerance dual LP certificate** (`shift` folded into `v_cert`):
  - `(12, 4)`: `all = 1.932566` (up `+0.0652` from `1.867379`!), `AF = 1.953125`;
  - `(15, 5)`: **`all = 2.156774 > 2`** (up from `2.151973`!), **`AF = 2.165376 > 2`** (both dually certified to `<1e-6`, zero solver trust!).

### Polish 2 (`Thm G51(b)–(c)` Two Clean Rigor Clarifications)
1. **Factor-of-2 slack in `Thm G51(c)` (L58–59):** Negating both (i) and (ii) spends $7^{\delta n}$ on $\max r_m(w)$ AND $7^{-\delta n}$ on the expectation ratio, yielding $7^{-(E_{\mathrm{fixed}} + 2\delta + o(1))n} < 7^{-\min(m R_{\mathrm{need}}, R_W^*) n}$. State explicitly $\delta(p) < \frac{1}{2}(\min(m R_{\mathrm{need}}, R_W^*) - E_{\mathrm{fixed}}(p; c, m))$ (e.g., $\delta(p) = \frac{1}{3}\text{gap} > 0$).
2. **Even vs Odd $m$ (`m = 7, 39` in L51 & L54):** Clarify cleanly that the 4-line Bochner positivity proof of $E_{\mathrm{fixed}} < R_W^*$ in `Thm G51(b)` is for **even** $m = 2k \ge 2$ (which already kills 100% of the wedge!), while the sharpened **odd**-$m$ benchmarks (`m = 7` on `(0.75, 0.05, 0.20)` and `m = 39` on `(0.96, 0.02, 0.02)`) are rigorously certified by the tilted Sanov/Cramér saddle-point upper bound on $\mathbb{E}_{T(p)}[\hat{\psi}_1(c\sum u_i)]$ (which holds for ALL $m \ge 2$ since $\hat{\psi}_1 \ge 0$ pointwise). *(Also sync `verify_gen17_fourier.py` docstring L23 `0/793` vs report `0/196` on `25x25` vs `50x50` grid.)*

---

## 3. Concrete Phase D Targets
1. **Upgrade `Thm G50(a)` $\to$ `Thm G50(a)'`:** Fix the cyclic-orbit LP bug and bank the dually certified `(12,4)` `1.932566` and `(15,5)` `2.156774 / 2.165376 > 2` bounds.
2. **Polish `Thm G51(b)–(c)` & Integrate Oracle `G17-F1` / `G17-F2`:** Incorporate the $\delta < \frac{1}{2}\text{gap}$ and odd-$m$ Sanov clarifications, integrate `G17-F1`'s expanded `(12,4)` escape census & `min(h_0)` scaling, AND analyze `G17-F2`'s real-code dichotomy audit (`(5,2),(7,3),(8,4),(10,4)`) to pinpoint whether real high-rate edge-free codes sit in Branch (i) (BSG–Freiman additive collapse) or Branch (ii) (coordinate anti-concentration) — setting up the sharpest possible Gen 18 kill-shot on $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$!
