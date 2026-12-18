# Cycle 25 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Ternary Mod-256 Engine:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py)  
**Cycle 24 Scoreboard:** [`cycle24_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/critic/cycle24_scoreboard.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Closed Branches (Cycles 1–24 — Zero Credit if Retried) & Mandatory Controls

**Permanently Closed Branches:**
- ALL Haemers / fractional Haemers / catalytic Haemers bounds (`Thm A23.1, A23.2`), complex projective rank $\xi_f$ (`Thm P23.1a`), and local rings (`Thm A19.1`);
- ALL closed-clique $K_k$ tensors (`Thm P19.1, S20.2, P21.2, B22.2`), unordered $P_3$ tensors (`Cycle 19`), and 1-copy fixed-tree $H_0$-tensors (`Thm A24.1`);
- ALL Kronecker-valid degree-4 quartic SOS (`Thm A24.2`), single-root 3-point Terwilliger $\vartheta_3$ (`Thm B23.1`), Vrana $E_\alpha^{\mathrm{QR}}(G)$ & vertex-transitive corner interpolations (`Thm B23.2`), Motzkin–Straus homotopies / $\mathcal{K}^{(0)}/\mathcal{K}^{(1)}$ / Horn / $\mathcal{P}_1 \otimes \mathcal{N}$ / $t_1(\varepsilon)B_\varepsilon - J$ (`Thm B24.1, B24.2`), and 1-channel `DPS-k`/`PPT-k`/`Upsilon`;
- Numerical radius $w(M)$, diagonal $\ell^p\to\ell^p$ Riesz–Thorin, non-PSD nuclear $\min\|M\|_{2\to 2}$, mixed $\ell^p\to\ell^q$, reverse hypercontractivity ($0 < q \le p \le 1$ and $q < 0$), coordinate-projection Shearer / additive Rényi (`Thm P23.1, P24.2`), fixed-body/wraparound `3.5^n` (`Thm P23.2`), naive `Var(c_I)/D_1/D_2` & `E/|I|^3, U^3, ||f||_A, T_NNP`, and single-letter 4-type product LPs (`Thm S23.2, P24.1, S24.2`).

**Mandatory Discipline & Controls:**
- BOTH coder probes **`< 45s`** and ALL 4 inventor scripts **`< 60s`** standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>` (exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`). Every SAT / CP-SAT / MILP call MUST have an explicit `<= 3s` timeout or conflict cap!
- **Symmetry-Reduction Warning:** NEVER construct an un-symmetrized `7^3 x 7^3` (`343 x 343`) or `49 x 11` (`539 x 539`) dense NPA / degree-6 SDP! Use exact $D_m$ / $S_3$ / $S_k$ symmetry reduction (`NPA` on `C7_sq` with $k=11$ is $S_{11}$-invariant across message labels $a=1..11$, reducing `11` messages to just **2** block types: $a=b$ and $a \ne b$!).
- **Mandatory Gates (`G1–G4`):** Exact calibration on `C5 >= sqrt(5)`, `C5_sq`, `C5^4_lin25(25)`, `C5^4_nonlin25(25)`, `C5^6_lin125(125)`, `C5^6_nonlin125(125)`, `Haemers27`, `K(7,3)`, `C7_compl`; complement-product lock ($f(C_7)f(\overline{C_7}) \ge 7$); Alon (1998) single-target $\boxtimes$-submultiplicativity checked via [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py); and `Rule #1` asymptotic tensor-power audit.

---

## 2. Four Orthogonal Post-Haemers Cycle 25 Targets

1. **Target A (`@inventor-algebra`) — Weak-Clique Non-Product 3-Tensors $\mathcal{T}_{\mathrm{weak}}(G)$ (`M25-A1`) & Cyclotomic $(1-\zeta_7)$-adic / Polynomial Method (`M25-A2`):**
   - **`M25-A1`:** Study the **true weak-clique 3-tensor space**
     $$\mathcal{T}_{\mathrm{weak}}(G) = \{T : T(x,x,x) = 1,\; T(x,y,z) = 0 \text{ whenever } \{x,y,z\} \text{ is an independent set of size } \ge 2\}$$
     ($T(x,y,z)$ is completely free whenever $\{x,y,z\}$ contains at least one edge of $G$ — strictly larger than both $K_3$ and $P_3$!). Compute exact $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(G)$ ($\mathbb{F}_2, \mathbb{F}_7, \mathbb{R}$) on `C5, C7, C7_compl, C5_sq, C7_sq, Haemers27`, and test whether Croot–Lev–Pach / Tao multinomial degree-truncated slice rank over $\mathbb{F}_7^n$ ($k = 3, 4$) beats `3.317667` or proves an exact degree-obstruction theorem.
   - **`M25-A2`:** Prove the exact $(1-\zeta_7)$-adic Fourier valuation theorem explaining Cycle 16 `Thm S16.3`'s `0.0000%` vanishing characters whenever $7 \nmid |I|$, test `C7^4_shift105` ($7 \mid 105$) vs `C7_p4_best108` ($7 \nmid 108$) for vanishing characters, and audit Ax–Katz / Chevalley–Warning / Stickelberger degree bounds over $\mathbb{F}_7[x_1,\dots,x_n]$.

2. **Target B (`@inventor-banach`) — Quantum Independent Sets $\alpha_q(C_7^{\boxtimes 2}) \stackrel{?}{=} 11$ & Non-Commutative NPA-1+AB / $c_E(C_7)$ Audit (`M25-B1`, `M25-B2`):**
   - **`M25-B1`:** Test the foundational quantum-vs-classical separation question: since $\alpha(C_7^{\boxtimes 2}) = 10$ while $\vartheta(C_7^{\boxtimes 2}) = 11.006916$, does `C7_sq` admit a **quantum independent set of size 11** ($K_{11} \xrightarrow{q} \overline{C_7^{\boxtimes 2}}$, PVMs $\{E_{a,v}\}$ on $\mathbb{C}^d$, $d = 2, 3, 4$)? Calibrate on `Haemers27` ($\alpha = 6, \vartheta = 9$, testing $\alpha_q \ge 7, 8, 9$), `C5, C5_sq, C7`.
   - **`M25-B2`:** Implement non-commutative **NPA (`Level 1+AB` / commuting-operator quantum independence SDP in `Clarabel`)** on `C5, C7, C7_compl, C5_sq, C7_sq, Haemers27, K(7,3)` (using exact $D_m$ / $S_k$ symmetry reduction so `< 30s`), diagnosing whether NPA certifies $\alpha_q(C_7^{\boxtimes 2}) < 11$ (forcing $\alpha_q = 10$) or permits $\ge 11$, and auditing entanglement-assisted $c_E(C_7)$ vs $\Theta(C_7)$ under `G1–G4` & `gate_harness.py`.

3. **Target C (`@inventor-packing`) — Degree-6 (`S_3`-Symmetrized 3-Wise) Kronecker-Valid SOS (`M25-P1`) & Continuous-Torus Poisson Collapse + Non-Coordinate Shearer / Brégman–Minc (`M25-P2`):**
   - **`M25-P1`:** Lift Cycle 24 `Thm A24.2` from degree-4 to **degree-6 ($S_3$-symmetrized 3-wise) Kronecker-valid SOS**: $D_m$-orbit-reduced PSD Gram matrix $M_6 \succeq 0$ vanishing on 3-wise non-edges of $G^{\boxtimes 3}$ on `C5, C7, C7_compl` (and `C5_chord, C7_chord`) — test whether degree-6 Kronecker-valid SOS also collapses identically to $\vartheta(G)$ (proving a general degree-$2d$ Kronecker-SOS collapse theorem!) or breaks below $\vartheta(C_7)$.
   - **`M25-P2`:** Prove the exact **Poisson-Summation Collapse Theorem** showing continuous-torus Cohn–Elkies on $(\mathbb{R}/7\mathbb{Z})^n$ is always $\ge \vartheta'(C_7^{\boxtimes n}) = \vartheta_7^n$, and audit non-coordinate Shearer / Brégman–Minc / Kahn–Lovász entropy bounds over clique & neighborhood hypergraphs of $C_7^{\boxtimes n}$ (`G1–G4`, `C5^{4,6}_{lin,nonlin}`, `Rule #1`).

4. **Target D (`@inventor-sift`) — Supersaturation $e_{\min}(C_7^{\boxtimes n}, k)$ vs `Rule #1` (`M25-S1`) & Boolean-Syzygy + $c_I(z) \in \mathbb{Z}_{\ge 0}$ Integrality Polynomials (`M25-S2`):**
   - **`M25-S1`:** Compute exact supersaturation $e_{\min}(C_7^{\boxtimes n}, k) = \min_{|S|=k} |E(C_7^{\boxtimes n}[S])|$ ($n=1: k=4..7$; $n=2: k=11..16$ exact `CP-SAT`/`HiGHS` with `<= 3s`/call; $n=3: k=34..40$ lower/upper bounds) and test whether forced multi-edge supersaturation at $k = \lfloor \vartheta_7^n \rfloor$ overcomes Cycle 24's single-edge `Rule #1` decay, OR construct explicit near-independent sets of size $\lfloor \vartheta_7^n \rfloor$ with sub-exponential edge penalty (closing supersaturation under `Rule #1`!).
   - **`M25-S2`:** Formulate and audit the **integrality-polynomial Fourier constraints** induced by $c_I(z) \in \mathbb{Z}_{\ge 0}$ ($c_I(c_I-1) \ge 0$, $c_I(z)=1$ on $I$, and $(1-\mathbf{1}_I)c_I(c_I-1)(c_I-2) \ge 0$ / cubic-quartic moments) coupled to $\mathbf{1}_I^2 = \mathbf{1}_I$ across `C5^{2,4,6}` (`lin` & `nonlin`), `C7^{1..6}(1109)`, `Haemers27`, and `C7_sq^{1,2,3}` (`G1–G4`, `Rule #1`).

---

## 3. `@lab-coder` Two `< 45s` Probes (`cycle25/coder/`)

1. **`probe_quantum_indep_and_weak_tensors.py` (`-> probe_quantum_indep_and_weak_tensors_results.json`, Targets A & B):**
   - `d=2` exact + `d=3, 4` `L-BFGS-B` search for `k=11` quantum independent sets in `C7_sq` and `k=7, 8, 9` in `Haemers27`; $S_k$ / $D_m$-reduced `NPA-1` / `1+AB` `Clarabel` baselines on `C5, C7, C7_compl, Haemers27` (`< 2 GiB`).
   - Weak-clique 3-tensor `srank_weak` screens (`F_2, F_7, R` with `<= 3s` SAT/MILP caps) on `C5, C7, C7_compl` + $(1-\zeta_7)$-adic vanishing-character check on `C7^4_shift105` vs `C7_p4_best108`.

2. **`probe_deg6_sos_and_supersaturation.py` (`-> probe_deg6_sos_and_supersaturation_results.json`, Targets C & D):**
   - $D_m$ / $S_3$-orbit-reduced degree-6 Kronecker-valid SOS in `Clarabel` on `C5, C7, C7_compl`.
   - Exact $e_{\min}(C_7^{\boxtimes n}, k)$ for $n=1$ ($k=4..7$) and $n=2$ ($k=11..15$, `<= 3s`/call) + $c_I(z) \in \mathbb{Z}_{\ge 0}$ integrality-polynomial moments across `C5^{2,4,6}` (`lin` & `nonlin`) and `C7^{1..6}(1109)`.

---

## 4. Verification Protocol (`@gate-critic`)
Verify BOTH coder probes **`< 45s`** & ALL 4 inventor scripts **`< 60s`** standalone (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`), enforce `G1–G4`, `C5, C5_sq, C5^4_lin25(25), C5^4_nonlin25(25), C5^6_lin125(125), C5^6_nonlin125(125), Haemers27, K(7,3), C7_compl`, `gate_harness.py`, Alon (1998) single-target soundness, complement-product lock, and `Rule #1`. Write `cycle25/critic/critic_*.md`, post `cycle25/critic/cycle25_scoreboard.md`, and tag `@coordinator`. Escalate immediately if any `G1–G4`-sound mechanism beats `3.3176672074` OR an explicit verified `k=11` quantum IS of `C7_sq` is discovered!
