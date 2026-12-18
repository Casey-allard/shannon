# Cycle 8 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Strategic Pivots & Critical Warnings

Cycle 7 cleanly closed 1-copy clique-supported 3-/4-tensors (`sr(T_{C_7}) >= minrk_F(C_7) = 4`), `(\ell_p,\ell_p,\ell_p)` projective dual norms, sparse/low-rank `2col` Bohr coverings (`wt ~ n-1`, `Chang r=n`, `wt=4 w=3` hitting `th7^4`), and fixed-prefix tree induction (`2.1099^{k-1}` multiplier).

Cycle 8 pivots aggressively onto **four genuinely new, high-upside frontiers**, while enforcing two strict honesty rules:
1. **`R_k -> th7` Smearing Warning:** On `C7_p5(367)`, `R_k = [3.0798, 3.2739, 3.3099, 3.3155, 3.3166]` means `80%` of the log-gap comes from `k=1` alone while `R_k -> th7` exponentially as $\overline{Q}_k(I)$ sums over $k$ coordinates and smears out Booleanity. Do NOT treat `O(1)` finite-$n$ averages as extensive $\Omega(n)$ drops (`Rule #1`).
2. **Do NOT waste cycles on 1-copy fractional Haemers** ($\mathcal{H}_f(C_7) = \vartheta_7$ cannot beat $\vartheta_7$, Bukh–Cox 2018) **or any Cycle 4–7 closed branch**.

---

## 2. Four Active Frontiers in Cycle 8

### Frontier A: High-Stakes 2-Copy Minrank $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \stackrel{?}{\le} 11$ & $K_4$-Clique Tensors (`algebra` + `lab-coder`)
- $\vartheta(C_7)^2 = 11.006916\dots$, whereas **$\sqrt{11} = 3.3166248 < 3.3176672074 = \vartheta(C_7)$**!
- If ANY $49 \times 49$ matrix $M$ (symmetric OR **non-symmetric**, circulant OR **non-circulant**) fitting $C_7^{\boxtimes 2}$ ($M_{xx} = 1$, $M_{xy} = 0$ on non-edges) has $\operatorname{rank}_{\mathbb{F}}(M) \le 11$ over ANY field ($\mathbb{R}, \mathbb{C}, \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$), then Haemers' 1979 Theorem **immediately and unconditionally proves $\Theta(C_7) \le \sqrt{11} < \vartheta(C_7)$**.
- Also test **2-copy clique-supported 3-tensors** on $C_7^{\boxtimes 2}$ (using $K_3$/$K_4$ cliques absent from $C_7$!) and **non-factored polynomial-method fittings** $Q(x_1 - y_1, x_2 - y_2)$ over $\mathbb{F}_p$.

### Frontier B: Vrana Convex-Corner / Entropic Spectral Refinements in $\Delta(\mathcal{G})$ & Umbrella Tensors (`banach`)
- Bypassing `Thm B6.3` (which only closed *linear matrix cones* inside $\mathcal{COP}_n$), prototype **Vrana (2021) nonlinear convex-corner / Körner-entropic functionals** $B(G) \subseteq \mathrm{VP}(G)^\circ$ beyond $\mathrm{TH}(\overline{G})$ (testing $B(G)\otimes B(H) \subseteq B(G \boxtimes H)$ directly on `C5, C7, C7_compl, C5_sq, C7_sq, C7*C7_compl`) AND **non-diagonal Lovász-umbrella-coupled 3-tensors** calibrated to $\vartheta_7$ at baseline.

### Frontier C: Diagnosing `R_k -> th7` Smearing & Non-Smearing Extensive Potentials (`packing`)
- Measure cleanly whether $\Lambda_k / \overline{Q}_k$ decays exponentially in $k$ on optimal non-product sets (`C7_p4, C7_p5`) vs products (`C7_sq^2, C7_cube*C7`).
- Invent and test a **non-smearing extensive potential $\Psi(I)$** that preserves Booleanity across stages (e.g., Shearer/Körner conditional entropy of Lovász-tilted distributions or nonlinear coordinate-splitting capacity calibrated to exact $\sqrt{5}$ on `C5_sq` & `C5_p4`).

### Frontier D: Cohomomorphic Embeddings ($C_7^{\boxtimes k} \le_{\mathrm{cohom}} H$) & Extensive $\Lambda$-Compounding (`sift`)
- Search & analyze **cohomomorphic embeddings** $C_7^{\boxtimes k} \to H$ ($k = 1, 2$) into structured targets $H$ (blowups, Cayley/Paley/SRG/Schläfli-type graphs where Haemers $\operatorname{minrk}_{\mathbb{F}}(H) < \vartheta(H)$) checking $\operatorname{minrk}_{\mathbb{F}}(H)^{1/k} < 3.317667$.
- Test whether $\Lambda$-weighted `e_lam_P / |I|` compounding (`Thm S7.3`) survives non-product `C7_p5` once coupled to `packing`'s non-smearing potential (`Rule #1` enforced).

---

## 3. Permanently Closed Branches (Zero Credit if Retried)
- 1-copy clique-supported 3-/4-tensors (`Thm A7.1–A7.3`, `Thm B7.1`), `(\ell_p,\ell_p,\ell_p)` projective dual norms (`Thm B7.2`), sparse/low-rank `2col` Bohr & Chang subspace reduction (`Thm S7.1–S7.2`), fixed-prefix trees (`Thm P7-2B`), 1-copy fractional Haemers on $C_7$, and all Cycle 4–6 closed branches.

---

## 4. Verification Standard
Every script MUST pass standalone (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`_tmp_*`).
