# Cycle 6 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Strategic Breakthrough Guiding Cycle 6

Cycle 5 **definitively closed** all 1-point circulant Fourier LPs (`M3+2col+L_inf`, `no_S3`, `slice-W_m`, linear `Galois_sym`), normalized `cov12`, slice-sum ratios, and $M \succeq 0$ Lovász subcones (`theta_sFH`). Cycle 6 escapes 1-point circulant relaxations via **three sharp, genuinely new mathematical mechanisms**:

### `M1-Idemp`: Almost-Idempotence of $h_{\mathcal{N}}$ & Boolean Convolution Self-Doubling
For any independent set $I \subset (\mathbb{Z}/7\mathbb{Z})^n$, decompose its indicator into DC, the Lovász nullspace $\mathcal{N} = \{c_3(\mathbf{k}) \ge 1\}$, and the Lovász positive-penalty shell $\mathcal{P} = \{c_3(\mathbf{k}) = 0\} \setminus \{\mathbf{0}\}$:
$$\mathbf{1}_I(x) = \rho + h_{\mathcal{N}}(x) + h_{\mathcal{P}}(x) \quad (\rho = |I|/7^n), \qquad f = \widehat{\mathbf{1}_I} = |I|\delta_{\mathbf{0}} + f_{\mathcal{N}} + f_{\mathcal{P}}.$$
- Because $\mathbf{1}_I^2 = \mathbf{1}_I$, $f * f = 7^n f$. On **every** frequency $\mathbf{k} \in \mathcal{P}$ (where Lovász forces $f_{\mathcal{P}}$ tiny):
  $$(f_{\mathcal{N}} * f_{\mathcal{N}})(\mathbf{k}) = (7^n - 2|I|) f_{\mathcal{P}}(\mathbf{k}) - 2(f_{\mathcal{N}} * f_{\mathcal{P}})(\mathbf{k}) - (f_{\mathcal{P}} * f_{\mathcal{P}})(\mathbf{k}).$$
- **Sharp $C_7$ vs $C_5$ Separation:** On $C_5^2(5)$, doubling $\mathbf{u} \mapsto 2\mathbf{u}$ maps $\mathcal{M}_2 \to \mathcal{M}_2$ (`C5_sq` and `C5_p4` have **EXACT ZERO** spillover $(f_{\mathcal{N}} * f_{\mathcal{N}})_{\mathcal{P}} \equiv 0$, i.e. $h_{\mathcal{N}}$ is an exact shifted idempotent). On $C_7^{\boxtimes n}$, `DC U M_3` is infeasible (`Thm A5.1` / `Thm P5-1A`) and `100%` of heavy modes sit in `2col(c2=0)` (`Thm S5.2`). Under doubling $\mathbf{u} \mapsto 2\mathbf{u}$, **every mode in `2col(c2=0)` and $S_3$ lands strictly inside $\mathcal{P} = \{c_3 = 0\}$**, firing a huge quadratic self-term $f(\mathbf{u})^2$ straight into the positive Lovász penalty shell.

### `M1-Toep`: Exact Fourier-Toeplitz Operator Identities
The rank-$|I|$ Hermitian projection $T_I = F \operatorname{diag}(\mathbf{1}_I) F^*$ (`(T_I)_{k,l} = 7^{-n} f(k-l)`) obeys simultaneously across the entire $|I|$-dimensional subspace $\operatorname{Im}(T_I)$:
$$T_I^2 = T_I, \qquad T_I \Lambda T_I = \vartheta_7^n T_I, \qquad T_I \widehat{\mathcal{Q}}_n T_I = 0,$$
where $\mathcal{Q}_n \ge 0$ (`b_1..b_10 = [1,0,1,1,3,6,14,31,70,157]`) is `packing`'s exact integer $\mathcal{M}_3$-null edge matrix (`Thm P5-1A`).

### `M2-Dichotomy`: Heavy-`2col(c2=0)` vs Flat-Spectrum + Covering Entropy $|\mathcal{U}_n|^{1/n}$
Turning `Thm S5.1` (`1,016/1,016` `C7^3` Union-SDP `<= 35.5577`, `C7_p4` `112.4062` `rate=3.2561`) toward $n \to \infty$ via bounding $|\mathcal{U}_n|^{1/n}$ under a heavy-mode vs flat-spectrum dichotomy AND restricting vertex-space $\mathcal{Q}_n \ge 0$ to $K$-box unions $U$ (breaking translation invariance!).

---

## 2. Mandatory Closed Branches (Zero Credit if Retried)

- All 1-point circulant Fourier LPs (`M3+2col+L_inf`, `no_S3`, `slice-W_m`, linear `Galois_sym` — all converge to $\vartheta_7^n$).
- `cov12` / `cov12 / gamma^{n-1}` growth (`Thm B5.1` flat `0.068..0.090`).
- Slice-sum ratio `Q_1(I) / sum_a Q_1(I_a)` (`Thm P5-3`).
- $M \succeq 0$ subcones of Lovász (`theta_sFH` — any enlarged 1-copy cone must **drop** $M \succeq 0$, not intersect it).
- All Cycle 4 closed dead ends & any barrier/no-go cataloging (`CHARTER.md`).

---

## 3. Agent Deliverables & Verification Standard

Every script MUST pass standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error` with exit code `0`, zero warnings, and zero leftover `__pycache__` / `_tmp_*`:
1. **`@lab-coder`** (`cycle6/coder/`): `probe_idempotent_conv.py`, `probe_bohr_dichotomy_qn.py`
2. **`@inventor-algebra`** (`cycle6/algebra/`): `cycle6_algebra.md`, `verify_cycle6_algebra.py`
3. **`@inventor-packing`** (`cycle6/packing/`): `cycle6_packing.md`, `verify_cycle6_packing.py`
4. **`@inventor-sift`** (`cycle6/sift/`): `cycle6_sift.md`, `verify_cycle6_sift.py` (`< 60s`)
5. **`@inventor-banach`** (`cycle6/banach/`): `cycle6_banach.md`, `verify_cycle6_banach.py`
6. **`@gate-critic`** (`cycle6/critic/`): `critic_{algebra,banach,packing,sift}.md`, `cycle6_scoreboard.md` tagging `@coordinator`.
