# Cycle 4 Invention Report — `@inventor-sift`
**Track:** $GL_n(\mathbb{F}_7)$-Tilted Wide-Bohr Tensorization, Universal Partition No-Go, & `E12`/`E23` + $P_x(t)$ Integrality Floor Collapse  
**Artifacts:** [`cycle4_sift.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/sift/cycle4_sift.md), [`verify_cycle4_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/sift/verify_cycle4_sift.py), [`cycle4_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/sift/cycle4_sift_results.json)  
**Verified Run:** `130.19s` (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 python3 -B -u -W error`, exit `0`, zero warnings, clean `__pycache__`, bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), [`probe_tilted_bohr.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_tilted_bohr.py), [`probe_poly_shells.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_poly_shells.py), and [`verify_cycle2_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/sift/verify_cycle2_sift.py)).

---

## 1. Front 1: $GL_n(\mathbb{F}_7)$-Tilted Wide-Bohr Tensorization & Obstructions

### Theorem S4.1 (Universal Partition No-Go via Primal Lovász Fourier Positivity)
For $C_7$, the translation-invariant optimal primal Lovász SDP matrix $X_1^*$ ($\vartheta_7 = 3.31766721$) has circulant Fourier transform $\mu = [0.473952, 0, 0, 0.263024, 0.263024, 0, 0] \ge 0$, supported **exclusively on $\{0, \pm 3\}$** (on $C_5$, $\mu = [0.447214, 0, 0.276393, 0.276393, 0]$). Consequently, for **any** nonempty subset $B \subseteq (\mathbb{Z}/7\mathbb{Z})^n$ (axis-aligned, $GL_n(\mathbb{F}_7)$-tilted, Bohr, or arbitrary), normalizing $X^*[B] = (X_1^*)^{\otimes n}[B]$ by $\operatorname{tr}(X^*[B]) = |B|/7^n$ gives:
$$\vartheta(C_7^{\boxtimes n}[B]) \ge \frac{\mathbf{1}_B^\top X^* \mathbf{1}_B}{|B|/7^n} = \frac{7^n}{|B|} \sum_{\xi \in \{0,\pm 3\}^n} \mu(\xi) |\widehat{\mathbf{1}_B}(\xi)|^2 \ge \frac{|B|}{7^n}\vartheta_7^n \qquad \left(\iota(B) := \frac{\vartheta(C_7^{\boxtimes n}[B])}{(|B|/7^n)\vartheta_7^n} \ge 1\right).$$
Summing over **any** partition $(\mathbb{Z}/7\mathbb{Z})^n = B_1 \sqcup \dots \sqcup B_K$ unconditionally gives $\sum_{k=1}^K \vartheta(C_7^{\boxtimes n}[B_k]) \ge \vartheta_7^n$. Thus a $GL_n(\mathbb{F}_7)$-tilted Bohr partition can never beat $\vartheta_7^n$ by summing cell bounds; it requires a **universal single-cell capture theorem** with $c(B, I) = |I \cap (B+s)|/|I| > \vartheta(C_7^{\boxtimes n}[B]) / \vartheta_7^n$ (equivalently $\mathrm{gain}(B, I) > \iota(B)$).

### Fixed-Rank $r=1,2$ Degradation & Block-Diagonal $2+1$ / $2+2$ Failure
1. **Fixed-Rank $r = 1, 2$ Tilted Bohr Sets ($H = \Gamma_r^\perp$ Block-Fourier Clarabel SDP):** Because $B(\Gamma_r, w)$ preserves an $(n-r)$-dimensional subspace $H$, $\vartheta(C_7^{\boxtimes n}[B(\Gamma_r, w)]) \to \vartheta_7^n$ as $n$ grows (`C7_cube` `r=2,w=5`: `35.3970`, `ratio=0.9693`; `C7_p4` `r=1,w=4`: `119.7042`, `ratio=0.9880`; `C7_p4` `r=2,w=4`: `118.5195`, `impl=120.7557`, `ratio=0.9967`; `C7_p5` `r=1,w=4`: `thB=401.9435 == th7^5`, `impl=409.7591`, `ratio=1.0194`; `C7_p5` `r=2,w=3`: `thB=393.3551`, `impl=577.4454`, `ratio=1.4366`).
2. **Block-Diagonal `GL_2` Failure:** Searching all $8$ projective directions in $\mathbb{P}^1(\mathbb{F}_7)$ per $2$-coordinate block gives maximum `2+1` capture on `C7_cube(33)` of only **`12/33` (`0.3636`, `w=4`)** and **`21/33` (`0.6364`, `w=5`)**, and maximum `2+2` capture on `C7_p4(108)` of **`18/108` (`0.1667`, `w=4`)** and **`37/108` (`0.3426`, `w=5`)**.

### Full-Rank $GL_n(\mathbb{F}_7)$ Wide-Bohr Boxes $B_A(w)$ vs Controls & `Orbit #91` Evasion

| Set / Matrix $A \in GL_n(\mathbb{F}_m)$ | Box Widths | `|B|` / `m^n` | `nE` | Capture `cnt / M` | $\vartheta(C_m^n[B])$ (Solver) | Implied $\vartheta(B)/c$ | Ratio vs $\vartheta_m^n$ (`Rate`) |
|---|---|---:|---:|---:|---:|---:|---:|
| `C5_sq(5)` top-2 (`det=4`) | `(4,4)` | `16 / 25` | `39` | `4 / 5` (`0.8000`) | `4.7896` (`CLARABEL`) | `5.9870` | `1.1974` (`2.4468`) |
| `C7_sq(10)` top-2 (`det=3`) | `(4,4)` | `16 / 49` | `10` | `10 / 10` (`1.0000`) | `10.0000` (`CLARABEL`) | `10.0000` | `0.9085` (`3.1623`) |
| `C7_cube(33)` top-3 (`det=6`) | `(4,4,4)` | `64 / 343` | `82` | `28 / 33` (`0.8485`) | `33.5000` (`CLARABEL`) | `39.4822` | `1.0812` (`3.4051`) |
| `C7_cube(33)` top-3 (`det=6`) | `(4,4,5)` | `80 / 343` | `159` | `30 / 33` (`0.9091`) | `33.5000` (`SCS`) | `36.8500` | `1.0091` (`3.3277`) |
| `C7_cube(33)` top-3 (`det=6`) | `(4,5,5)` | `100 / 343` | `286` | `31 / 33` (`0.9394`) | `33.9130` (`SCS`) | `36.1009` | `0.9886` (`3.3050`) |
| `C7_cube(33)` top-3 (`det=6`) | `(5,5,5)` | `125 / 343` | `495` | `32 / 33` (`0.9697`) | `34.1447` (`SCS`) | **`35.2117`** | **`0.9642` (`3.2776`)** |
| `C7_cube` Controls (`Id` / `Rand1,2`) | `(5,5,5)` | `125 / 343` | `1036 / 571, 546` | — | `27.0000 / 29.6089, 30.5817` | — | `0.7394 / 0.8108, 0.8375` ($\vartheta_B/\vartheta_7^3$) |
| **`C7_cube` `Orbit #91` top-3** | `(5,5,5)` | `125 / 343` | — | **`25 / 33` (`0.7576`)** | `32.2986` (`SCS`) | **`42.6342`** | **`1.1675` (`3.4934`)** |
| `C7_cube` `Orbit #113` top-3 | `(5,5,5)` | `125 / 343` | — | `33 / 33` (`1.0000`) | `34.1450` (`SCS`) | `34.1450` | `0.9350` (`3.2442`) |
| `C7_p4(108)` top-4 (`det=4`) | `(3,3,3,3)` | `81 / 2401` | `3` | `61 / 108` (`0.5648`) | `79.0001` (`SCS`) | `139.8690` | `1.1545` (`3.4390`) |
| `C7_p4(108)` top-4 (`det=4`) | `(4,4,4,4)` | `256 / 2401` | `582` | `98 / 108` (`0.9074`) | `107.6030` (`SCS`) | `118.5829` | `0.9788` (`3.2999`) |
| **`C7_p4(108)` top-4 (`det=4`)** | **`(5,5,5,5)`** | **`625 / 2401`** | **`5457`** | **`108 / 108` (`1.0000`)** | **`109.5531`** (`SCS`) | **`109.5531`** | **`0.9043` (`3.2352`)** |
| `C7_p4` Controls (`Id` / `Rand1`) | `(4,4,4,4)` | `256 / 2401` | `4872 / 763` | — | `16.0000 / 88.1969` | — | `0.1321 / 0.7280` ($\vartheta_B/\vartheta_7^4$) |

- **Positive Finding:** On structured circulant witnesses (`C7_p4`, `C7_p5`), full-rank $GL_n(\mathbb{F}_7)$ alignment recovers high capture (`C7_p4`: `108/108` at `w=5`; `C7_p5`: `104/367` at `w=3`, `329/367` at `w=4`, `349/367` at `w=5`, `367/367` at `w=6`), and on `C7_p4 (5,5,5,5)` $\vartheta(C_7^4[B_A]) = 109.5531$ remains `9.57%` below $\vartheta_7^4 = 121.1522$ (`rate = 3.2352`), while `Identity` and random $GL_n$ boxes have strictly more edges and even lower $\vartheta_B$.
- **Exact Evasion Obstruction (`Orbit #91`):** Across all `1,016` optimal `C7_cube(33)` orbits, greedy `GL_3(F_7)` `w=5` captures span **`25..33/33`** (`median = 31`, `w=4` spans `19..33/33`, `median = 27`). Exhaustively searching **all `57` projective directions in $\mathbb{P}^2(\mathbb{F}_7)$ and all `7^3` shifts** on **`Orbit #91`** proves that **no** `GL_3(F_7)` `w=5` box captures more than **`26/33`**, and the top-3 box gives `impl = 42.6342 > 36.5173` (`ratio = 1.1675`). Thus single-cell $GL_n(\mathbb{F}_7)$ wide-Bohr capture fails universality across arbitrary optimal sets (`G2`/`G3`).

---

## 2. Front 2: `E12`/`E23` Shell Isolators & Single-Vertex Integrality Collapse

### Theorem S4.2 (`E12`/`E23` Power-Weight Law & Integrality Floor Collapse)
Let $c_j = \frac{1}{2\cos((2j-1)\pi/7)}$ ($c_1 \approx 0.554958$, $c_2 \approx 2.246980$, $c_3 \approx -0.801938$), $g_j(x) = P_x(c_j)$ for $P_x(t) = \sum_{k=0}^n N_k(x)t^k \in \mathbb{Z}_{\ge 0}[t]$, and $\mu = |I|/7^n$.
1. **Exact Shell-Weight Identities:** Evaluating $w_j(\xi) w_k(\xi) / (w_j(0)w_k(0))$ across $\xi \in \mathbb{Z}/7\mathbb{Z}$ yields exact exponential weights by Hamming weight $w(\xi)$ (verified to `< 1e-7` on `C7_sq..C7_p5`):
   $$\frac{E_{12}}{\mathrm{DC}_{12}} = \sum_{\xi \in \{0,\pm 1\}^n} \frac{|\widehat{\mathbf{1}_I}(\xi)|^2}{\mu^2} c_1^{w(\xi)}, \qquad \frac{E_{13}}{\mathrm{DC}_{13}} = \sum_{\xi \in \{0,\pm 2\}^n} \frac{|\widehat{\mathbf{1}_I}(\xi)|^2}{\mu^2} c_3^{w(\xi)}, \qquad \frac{E_{23}}{\mathrm{DC}_{23}} = \sum_{\xi \in \{0,\pm 3\}^n} \frac{|\widehat{\mathbf{1}_I}(\xi)|^2}{\mu^2} c_2^{w(\xi)}.$$
   Because $c_2 \approx 2.246980 > 1$, weight-$n$ active-shell modes are exponentially amplified by $c_2^n$ (`C7_p5`: weight-5 active fraction `0.41965` drives `E23/DC = 26.95184` while `act/dc = 0.51610` and `E12/DC = 1.00312`; across `1,016` `C7_cube` orbits, `act/dc in [0.24575, 1.23786]` and `E23/DC in [2.48192, 11.75414]`).
2. **Integrality LP Collapse via Cubic Unit Approximation:** Solving the exact `CLARABEL` minimax LP over distributions of single-vertex polynomials $P_x(t) \in t\mathbb{Z}_{\ge 0}[t]$ ($x \notin I$) with $P_x(c_1) \neq 1$, exact first moments $\mathbb{E}[P_x(c_1)], \mathbb{E}[P_x(c_2)], \mathbb{E}[P_x(c_3)], \mathbb{E}[P_x(1)]$, and `E11/DC, E12/DC, E23/DC >= 1`, the minimax bound on $\max(E_{11}/\mathrm{DC}, E_{12}/\mathrm{DC}, E_{23}/\mathrm{DC}, 2 - E_{13}/\mathrm{DC})$ **collapses exponentially toward `1.0000`**:

| $n$ | $\rho_1 = |I|/\vartheta_7^n$ | Minimax Ratio | `E11/DC` | `E12/DC` | `E23/DC` | Dominant LP Polynomial $N$ | $g_1(N)$ |
|---:|---:|---:|---:|---:|---:|---|---:|
| `2` | `0.90` / `0.9999` | `1.03083` / `1.02168` | `1.03083` / `1.01687` | `1.00000` / `1.02168` | `1.01700` / `1.02168` | `[1, 1]` | `0.862937` |
| `3` | `0.90` / `0.9999` | `1.00660` / `1.00511` | `1.00660` / `1.00511` | `1.00660` / `1.00511` | `1.00660` / `1.00511` | `[1, 1, 0]` / `[1, 1, 1]` | `0.862937` / `1.033852` |
| `4` | `0.90` / `0.9999` | `1.00101` / **`1.00063`** | `1.00101` / `1.00063` | `1.00000` / **`1.00000`** | `1.00091` / **`1.00031`** | `[0, 2, 1, 1]` / **`[0, 1, 4, 0]`** | `0.881723` / **`0.991639`** |

Notice `[0, 1, 4, 0]` achieves $|g_1 - 1| = 0.008361$ — the exact value observed in real `C7_cube` and `C7_p4` (`min|g1 - 1| = 0.008361`). Single-vertex $P_x(c_1) \neq 1$ integrality cannot force an $\Omega(n)$ floor on `E12`, `E23`, or active-shell mass; any floor must use **multi-vertex adjacency** or **Boolean Galois conjugation (`Thm P4-2B`)**.

---

## 3. Honest Charter Gate Scorecard (`G1`–`G4` + `gate_harness.py`)

| Candidate / Result | `G1` ($C_5$) | `G2` ($\overline{C_7}$ & Nonlinearity) | `G3` (Products & `gate_harness.py`) | `G4` ($< 3.317667$) |
|---|---|---|---|---|
| **Universal Tilted-Bohr Partition (`Thm S4.1`)** | **PASS** (`2.236068`) | **PASS** (lock `7.0`; `2.109916`; universal) | **PASS** (`FULL_PASS`) | **OPEN** (`C7 = 3.317667`) |
| **Naive Single-Cell `GL_n` Aligned Box** | **PASS** on $C_5$ | **FAIL** (`Orbit #91` `42.6342 > 36.5173`) | **FAIL** (`harness` `C7_sq(10.0 < 10.620026)`) | **FAIL** (non-universal) |
| **`E12`/`E23` + Single-Vertex $P_x(c_1) \neq 1$** | **PASS** | **NO-GO** for $\Omega(n)$ floor (`1.000627 -> 1`) | **PASS** (identities hold $\forall n$) | **OPEN** (`Thm S4.2`) |

---

## 4. Cycle 5 Mutations & Cross-Pollination Bridges

- **Mutation M1 (`Boolean-Galois Multi-Cell Covering vs Single-Box Capture`):** Because `Thm S4.1` rules out partition-sum drops and `Orbit #91` proves single-cell `GL_n(F_7)` width-5 boxes miss up to `7/33` of optimal sets, test whether **union of $2$–$3$ translated/tilted boxes** OR **Boolean Galois active-shell coupling** (`Thm P4-2B` $\widehat{\mathbf{1}_I}(3\mathbf{k}) = \sigma_3(\widehat{\mathbf{1}_I}(\mathbf{k}))$) bounds $\alpha(I \cap B_A) + \text{leak}$ jointly across `Orbit #91` and `C7_p5`.
- **Mutation M2 (`Multi-Point Coupling Beyond Single-Vertex P_x`):** Replace single-vertex LP constraints (`Thm S4.2`) with **$L^4$ / edge-free 2-point constraints** ($H_k(x, x')$ from `probe_poly_shells.py` + `|N(g1(x)-1)| >= 1`) that forbid uniform placement of unit approximations like `[0, 1, 4, 0]`.
- **Cross-Pollination Bridges:**
  - **To `@inventor-packing`:** Directly addresses your Cycle 4 `M2` (`condition p_I(k) inside r=4, w=4 tilted Bohr boxes`): our `Orbit #91` exhaustive proof (`max = 26/33` for $w=5$) and `Thm S4.1` show that conditioning $p_I(\mathbf{k})$ on a single $GL_n$ box cannot directly assume high capture on arbitrary sets, whereas our `C7_p4 (5,5,5,5)` (`109.5531 < 121.1522`) confirms strong $\vartheta$-contraction on aligned sets once `Thm P4-2B` forces non-zero $S_1/S_3$ structure.
  - **To `@inventor-algebra` & `@inventor-banach`:** `Thm S4.2` closes Cycle 3 Mutation `M2` (`E12`/`E23` + $P_x(c_1) \neq 1$ collapses to `1.0006` at $n=4$), confirming your `Thm A4.1`–`A4.2` and `Thm B4.1`–`B4.2` focus on **multi-vertex slice/Boolean induction** rather than 1-vertex polynomial integrality.
