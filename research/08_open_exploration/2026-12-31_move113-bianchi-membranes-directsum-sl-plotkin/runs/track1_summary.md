# Move 113 Track 1 Summary — Discrete $\mathbb{Z}_7$ Bianchi Vortex-Membrane Dichotomy (`S1` Upper)

- **Status:** `PASS` (verified single-threaded under `python3 -B -W error`, `N <= 500` dense cap, sparse checks for `I_108`, `I_367`, `d6_1109`, `C5_tree7/9`, `C_9^{\boxtimes 3}`).
- **Artifacts:**
  - Report: [`phase1_moves/TRACK1_BIANCHI_MEMBRANES_S1.md`](../phase1_moves/TRACK1_BIANCHI_MEMBRANES_S1.md)
  - Verifier: [`checks/check_track1_bianchi_membranes.py`](../checks/check_track1_bianchi_membranes.py)
  - Curated JSON: [`data/track1_bianchi_membranes.json`](../data/track1_bianchi_membranes.json) (`allow_nan=False`, `35,652` bytes)

## Headline Results & Rigor Labels

1. **`M113.T1.1` (`proved (written proof, independently reviewed)`):** Exact Discrete $\mathbb{Z}_7$ Gauge Field & 3D Cube Bianchi Identity on $(U_3(j), \chi_j)$: $w(\square) \in \{-7,0,+7\}$ and $\sum_{\square \in \partial c} w(\square) = 0$ in $\mathbb{Z}$ on every full 3D cube in $U_3(j)$ ($n \ge 4$), forcing even nonzero face counts $\{0,2,4,6\}$ and forbidding interior vortex-membrane endpoints inside $U_3(j)$.
2. **`M113.T1.2` (`computer-assisted (exact arithmetic)`):** Certified `0` Bianchi violations across `0/0` cubes on `I_3..I_33` and all $C_5$ controls (`C5_2`, `C5_4_KF`, `C5_tree5/7/9` with `N_3=0, p_2=0`), plus nontrivial full 3D cubes on `I_108` (`42` cubes, `34` active), `I_367` (`1,428`, `1,148`), `d6_1109` (`45,008`, `16,329`), and `I_10^2` (`420`, `0`), with `100%` weak-wall ($k \le 1$) vortices across `I_33..d6_1109`.
3. **`M113.T1.3` (`refuted`):** Vortex-free branch refutations: (a) $w \equiv 0 \not\Rightarrow$ global integer height lift (`PTS30_VFREE_H1` in $C_7^{\boxtimes 3}$ has `0/8` nonzero plaquettes yet $\pm 7$ staircase toroidal holonomy on all 3 axes); (b) global height lifts on all $n$ axes $\not\Rightarrow$ rate $\le 3$ (`I_{10}^{\otimes m}` at $\sqrt{10} = 3.162278$ and `PTS32_GLOBAL_LIFT` in $C_7^{\boxtimes 3}$ at $32^{1/3} = 3.174802 > 3$).
4. **`M113.T1.4` (`proved (written proof, independently reviewed)`):** Sharpened Cross-Axis Weak-Wall Vortex Bound ($C = 6$): via exhaustive Type-1 ($k=1$) multiplicity $\le 2$ per 7-ring and Opus's orientation-free column-window injection for Type-0 ($k=0, \tilde{d}_7 \neq 0$) edges, $\sum_j |V(j)| \le 6\,n(n-1)(n-2)\,2^{n-2}|I_n|\,\varepsilon$, yielding $\rho_V^{\mathrm{nom}} \le 18\varepsilon$ and $\rho_V^{\mathrm{full}} \le \frac{72\varepsilon}{1 - 4\varepsilon}$ ($\varepsilon < 1/4$).
5. **`M113.T1.5` (`proved (written proof, independently reviewed)`):** Audited `T_MDS(B, L)` ($U_3 = \emptyset, \varepsilon = 2.0$), `I_{10}^{\otimes m}` & $\{0,2,4\}^{(1-\lambda)n}\times I_{10}^m$ ($w \equiv 0$, slope `0.526803`), excluded straight periodic vortex tubes ($\sum c_j \le 20 < 21$), and isolated surviving obstructions to `G-a` / $\Theta(C_7) < \vartheta_7$ (sparse Bianchi-closed vortex gases at $\rho_V = \Theta(\varepsilon)$ and globally height-liftable families at $\varepsilon = O(\delta)$).
