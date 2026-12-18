# Gen 22 Phase A Surgical Audit — Track Spectrum (`#376`)

**Audit Script:** [`audit_gen22_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/redteam/audit_gen22_spectrum_a.py) (`63.08s`, `1T`, `prlimit --as=2147483648`, `-B -u -W error`, exit `0`, zero warnings, zero imports from `gen22/spectrum/`).

## Verdict: **CORE MATHEMATICS PASS (3/3 Theorems Verified); 2 Verification-Hygiene / Docstring Catches (`S22-1`, `S22-2`) for Phase D**

---

## 1. Independent Verification Summary

1. **`Thm S72(a)–(c)` (Tracial `NPA_2^{tr}`, 5-Line Layer-Cake `CPSD`, & `G3` Obstruction) — PASS:**
   - **Unreduced (zero $D_n$ assumption!) `NPA_2^{tr}` ZST dual PSD bounds:**
     - `K_2`: `1.000007` (`m=3, vars=3`)
     - `C_5`: **`2.000009 < sqrt(5)` (`G1` FAIL!)** (`m=16, vars=21`)
     - `C_7`: `3.000018` (`m=36, vars=99`)
     - `C_7^c`: `2.000018` (`m=22, vars=29`)
   - **5-Line Layer-Cake Proof (L21–23):** Hand-audited exact. Every unordered non-edge $\{x,y\}$ is counted once for $t \ge s$ (from $(x,y)$) and once for $s \ge t$ (from $(y,x)$), and $\int_0^\infty t\,\mathrm{Tr}(P_v(t))\,dt = \frac{1}{2}\mathrm{Tr}(A_v^2)$, yielding $\langle J, X\rangle \le (1 + \max_v \bar{\chi}_f(G[\overline{N}(v)]))\mathrm{Tr}(X)$ for all finite graphs $G$. Confirmed on independent random-IS-block multi-rank PSD mixtures (`C_5 <= 2.0`, `C_7 <= 3.0`).
   - **Gate `G3`:** Correctly identifies that all level-$k \ge 2$ moment/tracial bounds with $\varphi(C_5)=2, \varphi(C_5^2)=5$ fail $\boxtimes$-submultiplicativity.

2. **`Thm S73(a)–(c)` (Mod-7 Centroid Real-Symmetrization & Exact `Las_3^+(C_7^2) = Las_3(C_7^2) = 10`) — PASS:**
   - Independently verified `212` centered 3-sets $\to$ `35` $B_2$-orbits; `orb1` (`rep = ((0,0),(0,3),(3,1))`, `sz = 8`) has pairwise-disjoint closed neighborhoods $N[u] \cap N[v] = \emptyset$ (exact distance-3 2-packing triangle!).
   - **True Independent-Set Primal Feasibility Check (zero indexing/phase bugs):** On an actual size-10 maximum independent set $I_{10} \subset C_7^{\boxtimes 2}$, all `10` centroid-gauge real blocks satisfy `min_eig(M_re(y_{I10})) = -5.60e-16 >= 0` (`max_im = 5.6e-15`).
   - **Independent ZST Dual PSD Certificates:**
     - `Las_3^+ (K=29, orb1)`: `ZST_UB = 10.00002163`
     - `Las_3^+ (K=33, orb1+orb2)`: `ZST_UB = 10.00002260`
     - `SIGNED Las_3 (K=33, max|y| < 0.5)`: `ZST_UB = 10.00003546`
     - Dual `Tr(Z)` peaks match: `(1,3)=26.50, (1,2)=24.59, (2,3)=21.14, (3,3)=11.32`.

3. **`Thm S74(a)–(b)` (Unconditional `w = 5` Hyperplane Breakthrough & `C_7^5[1^perp]` Scaling) — PASS (at `K=3` & `K=11`):**
   - `7/7` weight-5 orbit census confirmed (`v_5 = (1,1,2,2,3)` unique at `theta' = TH7^5 = 401.942659`).
   - `C_7^5[1^perp]` (`K=11`, `C=38`, `vars=922`): `ZST_UB = 220.548361 < 225.651500 = th' < 232.311459 = th`.
   - `C_7^5[v_5^perp]` (`K=3`, `C=400`, `vars=2,090`): **True size-189 independent-set primal feasibility across ALL `400` blocks (`min_eig = -2.4e-14`)** + **`ZST_UB = 396.417016 < 401.942659 = TH7^5`** (`kappa_7^{Las_2^+}(5) <= 0.986253 < 1`, root `3.308495 < TH7`).
   - Gate `G1` ($C_5$): $U_2^{\oplus m} \subset (1,2,\dots,1,2)^\perp$ edge-free of size $5^m \implies \kappa_5^{\mathrm{Las}_2^+}(2m) = 1.000000$.

---

## 2. Surgical Catches to Patch in Phase D

### Catch `S22-1` — Docstring/Code Mismatch (`verify_gen22_spectrum.py` L24–25)
- **Observation:** Docstring L24–25 claims `"Top-2 B_2-orbits (16/212 = 7.5% of 3-sets, K=37, 615 vars): closes BOTH Las_3^+(C_7^2) = 10.00000017 ..."`, whereas the actual script (L498–500) and report (L43–44) run `orb1` (`sz=8`) + `orb2` (`sz=4`) = `12/212 = 5.66%, K=33, 567 vars` (`ZST_UB = 10.00000114` / signed `10.00003571`).
- **Required Patch:** Sync docstring and report cleanly in Phase D.

### Catch `S22-2` — Two Report/Docstring Claims Not Executed in `verify_gen22_spectrum.py`
1. **`K = 5` (`389.610530`, `kappa <= 0.969319`) on `C_7^5[v_5^perp]` (Report L57–58, Docstring L34–36):** `verify_gen22_spectrum.py` L836 ONLY executes `max_kp = 2` (`K = 3`, `ZST_UB = 396.417016`, `kappa <= 0.986253`). Independently attempting `K = 5` (`4,935` vars across `400` `5x5` blocks) via CVXPY under `prlimit --as=2147483648` (`2 GiB`) triggers `std::bad_alloc` inside CVXPY's canonicalizer!
   - **Required Patch:** In Phase D, either certify `K = 5` (or larger `K`) strictly inside `2 GiB` by passing CSC matrices directly to `clarabel` (bypassing CVXPY canonicalizer bloat) / integrating Oracle `G22-S1`, OR restrict the headline bound in `Thm S74(a)` to the `2 GiB`-certified `K = 3` ZST bound (`396.417016`, `kappa <= 0.986253`).
2. **`N = 49` Codim-2/Codim-3 `Las_2^+` Census (Report L66, Docstring L39):** Zero code in `verify_gen22_spectrum.py` computes `Las_2^+` on `N = 49` subspaces (`alpha = 14, 21`).
   - **Required Patch:** Add an explicit fast verifier block in Phase D for every claimed `N = 49` subspace (or omit unverified items from the Phase D theorem statement).

*Note on Gate `G3` (`W30.1(a)` + `G22-F2`):* Since `Las_2^+` is $\boxtimes$-supermultiplicative, single-copy `Las_2^+(C_7^5[v_5^\perp]) < \vartheta_7^5` does not auto-multiply across blocks; Phase D should keep this barrier explicit when fusing `G22-S1/S2`.
