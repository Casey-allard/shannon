# Lean-4 Theorem Specifications (Move 43 — `M43-C`)

> **READ-ONLY SAFETY:** These theorem specs live strictly inside `research/08_open_exploration/2026-12-24_move43-frey-cert-synthesis/`. **`ShannonC7/` is completely untouched.**

Each specification below corresponds to a **proved** or **computer-assisted exact** landmark result from Convocation 10 and Moves 40–43, ready for future pure-kernel Lean 4 formalization upon explicit authorization.

---

## 1. `T1-A2` — Cubic Galois Non-Integrality of $\vartheta(C_7)$

**Source:** Convocation 10 (`memos/01_T1_conv10_algebraic_frey.md`, `checks/a1_conv10_probes.json`)

**Statement:**
Let $u_1 := (2\cos(\pi/7))^{-1}$, $\vartheta_7 := 7/(1+2u_1)$, and $\bar\vartheta_7 := 7/\vartheta_7 = 1+2u_1$. Then:
1. $u_1^3 - 2u_1^2 - u_1 + 1 = 0$ (irreducible over $\mathbb{Q}$).
2. $\bar\vartheta_7^3 - 7\bar\vartheta_7^2 + 7\bar\vartheta_7 + 7 = 0$ (irreducible over $\mathbb{Q}$).
3. $\vartheta_7^3 + 7\vartheta_7^2 - 49\vartheta_7 + 49 = 0$ (irreducible over $\mathbb{Q}$, Galois conjugates $\{+3.317667,\; +1.274127,\; -11.591794\}$ of strictly distinct moduli).
4. **Corollary (`delta_n > 0`):** For every integer $n \ge 1$, $\vartheta_7^n \notin \mathbb{Q}$. In particular, for every independent set $I_n \subseteq V(C_7^{\boxtimes n})$, $\delta_n := \vartheta_7^n/|I_n| - 1 > 0$.

```lean
theorem vt7_cubic_minpoly :
    let u1 : ℝ := (2 * Real.cos (Real.pi / 7))⁻¹
    let vt7 : ℝ := 7 / (1 + 2 * u1)
    vt7 ^ 3 + 7 * vt7 ^ 2 - 49 * vt7 + 49 = 0

theorem vt7_pow_irrational (n : ℕ) (hn : 1 ≤ n) :
    ¬ ∃ q : ℚ, (q : ℝ) = (7 / (1 + 2 * (2 * Real.cos (Real.pi / 7))⁻¹)) ^ n

theorem delta_n_pos (n : ℕ) (hn : 1 ≤ n) (M : ℕ) (hM : 0 < M)
    (hbound : (M : ℝ) ≤ (7 / (1 + 2 * (2 * Real.cos (Real.pi / 7))⁻¹)) ^ n) :
    0 < (7 / (1 + 2 * (2 * Real.cos (Real.pi / 7))⁻¹)) ^ n / M - 1
```

---

## 2. `Q_H^+` — 32-Regular Supergraph & Lexicographic Blowup Co-Homomorphism

**Source:** Convocation 10 (`T3-1b`, `T3-0` A1 correction) · Move 41A (`m41a_qhp_anatomy_out.json`, `m41a_b49_nochordal_out.json`)

**Statement:**
Define $H := \{(a,b,c) \in \mathbb{Z}_7^3 : a + 2b + 3c \equiv 0 \pmod 7\}$ (`49` vertices, quotient $\mathbb{Z}_7^2$) and $H^\perp := \langle (1,2,3)\rangle$. Let $Q_H^+$ be the `49`-vertex Cayley graph on $\mathbb{Z}_7^2$ whose complement is $(\overline{C}_7^{\boxtimes 3})[H^\perp]$ (equivalently, adding the 6 symmetric edges `{(0,3),(0,4),(1,5),(3,0),(4,0),(6,2)}` to $Q_H$). Then:
1. $Q_H$ is 26-regular (22 non-edges) and $Q_H^+$ is 32-regular (16 non-edges), with $Q_H \subseteq Q_H^+$ (spanning supergraph).
2. There is an exact lexicographic blowup co-homomorphism: $Q_H^+[\overline{K}_7] \le Q_H[\overline{K}_7] \le C_7^{\boxtimes 3}$.
   *(Correction enforced: literal $Q_H \boxtimes \overline{K}_7 \le C_7^{\boxtimes 3}$ is FALSE.)*
3. $\alpha(Q_H^+) = \alpha(Q_H) = 4$, and $\vartheta(Q_H^+) = \vartheta'(Q_H^+) = \vartheta(Q_H) = \vartheta_7^3/7 \approx 5.2167547527$.
4. **One-way implication:** $\Theta(Q_H^+) = \vartheta(Q_H^+) \implies \Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$.

```lean
/-- Exact 49-vertex generating set of Q_H^+ on ZMod 7 × ZMod 7 (32 edges, 16 non-edges). -/
def qhpAdj (x y : ZMod 7 × ZMod 7) : Prop :=
  let d := (y.1 - x.1, y.2 - x.2)
  d ≠ (0, 0) ∧ d ∈ qhpEdges  -- 32 elements from m41a_qhp_anatomy_out.json["qh7"]["S_qp"]

theorem qhp_lex_blowup_to_c7cube :
    Nonempty (GraphHom (lexProduct qhPlus (emptyGraph 7)) (strongPow C7 3))

theorem qhp_alpha_eq_four : alpha qhPlus = 4

theorem theta_qhp_tight_imp_c7 (h : ShannonCap qhPlus = theta qhPlus) :
    ShannonCap C7 = theta C7
```

---

## 3. `Cay(S_7, S_{30})` — Exact `630` Disjoint `K_8`'s & Isolated Cyclic Shifts

**Source:** Convocation 10 (`Thm T1-A3`) · Move 41C (`m41c_cayley_cutplane_out.json`)

**Statement:**
On the symmetric group $S_7$ (`5,040` vertices), define the symmetric generating set $S_{30}$ of all non-identity permutations $\pi \in S_7$ such that $\pi(i) - i \in \{-1, 0, 1\} \pmod 7$ for all $i$. Then $|S_{30}| = 30$, $V(C_7^{\boxtimes 7}[(1^7)]) \cong S_7$ yields $C_7^{\boxtimes 7}[(1^7)] \cong \mathrm{Cay}(S_7, S_{30})$, and:
1. $S_7$ partitions into exactly $630 = 7!/8$ disjoint $K_8$ cliques, so $\alpha(\mathrm{Cay}(S_7, S_{30})) \le \vartheta(\mathrm{Cay}(S_7, S_{30})) = 630$.
2. The two cyclic shifts $\sigma_{\pm 1} : i \mapsto i \pm 1 \pmod 7$ are the unique elements of $S_{30}$ with degree $0$ in the induced neighborhood $N(\mathrm{id})$.
3. *(Finite falsifier recorded:)* Unlike $q=5$ ($\vartheta'(\mathrm{Cay}(S_5, S_{12})) \approx 29.0018 < 30$), Move 41C exact cutting-plane LP gives $\vartheta'(\mathrm{Cay}(S_7, S_{30})) \ge 629.999979$ (`drop=False`) vs `629.999999` (`drop=True`).

```lean
def S30 : Finset (Equiv.Perm (ZMod 7)) :=
  Finset.univ.filter fun π => π ≠ 1 ∧ ∀ i : ZMod 7, π i - i ∈ ({-1, 0, 1} : Finset (ZMod 7))

theorem card_S30 : S30.card = 30

theorem cay_S7_shift_isolated (π : Equiv.Perm (ZMod 7)) (hπ : π ∈ S30) :
    (∀ τ ∈ S30, τ ≠ π → τ⁻¹ * π ∉ S30) ↔ (π = Equiv.addRight 1 ∨ π = Equiv.addRight (-1))
```

---

## 4. `T3-STRESS` — `C_5^6` Triangular Keyed-Flat `I_3(f)`

**Source:** Convocation 10 (`Thm T3-STRESS`, `memos/03_T3_conv10_equality_frey.md`) · Move 41B & 42C

**Statement:**
Define $I_3(f) \subseteq \mathbb{Z}_5^6$ by
$$I_3(f) := \big\{(a,\, 2a,\, b+a^2,\, 2(b+a^2),\, c+ab+b^2,\, 2(c+ab+b^2)) : a,b,c \in \mathbb{Z}_5\big\}.$$
Then:
1. $I_3(f)$ is an independent set of $C_5^{\boxtimes 6}$ of size $|I_3(f)| = 125 = 5^3 = \vartheta(C_5)^6$.
2. Every fixed-$k$ cylinder marginal ($k \in \{1, 2, 3\}$) is uniform with $H_{\mathrm{cyl},k}/k = \ln 5$, permanently falsifying any fixed-$k$ stationary rule as a $\Theta(C_7) < \vartheta(C_7)$ witness.
3. Its exact `T2-Ribet-1` slice-Gram defect is $\le 8.33 \times 10^{-17}$ and its sanitized `Q_orth(0.5)` is $\le 3.94 \times 10^{-33}$.

```lean
def I3f : Finset (Fin 6 → ZMod 5) :=
  (Finset.univ : Finset (ZMod 5 × ZMod 5 × ZMod 5)).image fun ⟨a, b, c⟩ =>
    let y1 := b + a^2
    let y2 := c + a*b + b^2
    ![a, 2*a, y1, 2*y1, y2, 2*y2]

theorem I3f_indep_and_card : IsIndepSet (strongPow C5 6) I3f ∧ I3f.card = 125
```

---

## 5. `T2-M2*` — Track M Product Floor Inequality

**Source:** Convocation 10 (`M40A-1` / `Thm T2-M2*`) · Move 42B (`m42b_trackm_multifiber_and_karp_out.json`)

**Statement:**
For any $1 \le k \le m \le d$ and any independent set $I_m \subseteq V(C_7^{\boxtimes m})$ of size $\alpha_m$, the product-kernel distribution $q = \frac{1}{|I_m|}\mathbf{1}_{I_m} \otimes \mathrm{Unif}(\mathbb{Z}_7^{d-m})$ achieves
$$\Psi_{d,k}(q) \ge \alpha_m \cdot \vartheta_7^{d-m}.$$
In particular, at $(d,k)=(6,5),(7,5),(8,5)$ with $I_{367}$ ($\alpha_5 = 367$), the floor equals `1217.583865`, `4039.538062`, and `13401.842960`. Move 42B verified exact saturation (`ratio = 1.000000` at $\beta = 1$, `1.000053` flat residual at $\beta = 100$).

```lean
theorem trackM_product_floor {d k m : ℕ} (hk : k ≤ m) (hm : m ≤ d)
    (I : Finset (Fin m → ZMod 7)) (hI : IsIndepSet (strongPow C7 m) I) :
    (I.card : ℝ) * (theta C7) ^ (d - m) ≤ trackMSup d k
```

---

## 6. `Karp M_1 = 2.0` — Exact Bellman–Ford Certificate on `Q_H` and `Q_H^+`

**Source:** Move 42B (`m42b_trackm_multifiber_and_karp_out.json`)

**Statement:**
On the weight-$\le 2$ fiber-state transition digraphs $D(Q_H)$ (`588` states, `13,720` edges, `4,410` $w_2\to w_2$) and $D(Q_H^+)$ (`441` states, `6,370` edges, `1,764` $w_2\to w_2$), there exists a potential vector $\pi$ satisfying the Bellman–Ford dual inequality
$$\pi(v) - \pi(u) \ge w(u,v) - 2 \quad \forall (u,v) \in E(D),$$
with zero violation (`bf_dual_max_viol = 0.0`). Hence the maximum cycle mean is $\lambda_{\max}(D) \le 2$ (and $=2$ by self-loop / weight-2 cycles), sealing `T4-3B` Karp $M_1$ at weight $\le 2$.

```lean
theorem karp_dual_cert_le_two {V : Type*} (E : List (V × V × ℝ)) (π : V → ℝ)
    (h : ∀ e ∈ E, π e.2.1 - π e.1 ≥ e.2.2 - 2) :
    ∀ c : Cycle E, cycleWeight c / c.len ≤ 2
```

---

## 7. `B46` — Exact Pinch-Floor Crossing $p^* = 0.1238182\ldots$

**Source:** Move 42A (`m42a_tracial_w323_b49_out.json`)

**Statement:**
Define $f(p) := 2^{p-1}(5 + 2^p)$ for $p \in [0, 1]$. Then $f$ is strictly increasing on $[0,1]$ with $f(0) = 3$, $f(1) = 7$, and a unique root $p^* = \log_2\!\big(\frac{-5 + \sqrt{25 + 8\vartheta_7}}{2}\big) \approx 0.12381820485186307$ satisfying $f(p^*) = \vartheta_7$.

```lean
theorem b46_crossing_closed_form :
    let vt7 : ℝ := 7 / (1 + 2 * (2 * Real.cos (Real.pi / 7))⁻¹)
    let x : ℝ := (-5 + Real.sqrt (25 + 8 * vt7)) / 2
    x / 2 * (5 + x) = vt7
```

---

## 8. `M43-A` — Exact Supporting Hyperplanes on `I_5` (`C_5^2`) and `H_3` (`C_7^3`)

**Source:** Move 43A (`m43a_branch_a_dual_cert_out.json`)

**Statement:**
For $P_n := \{p \in \Delta(\mathbb{Z}_q^n) : \hat{p}(\xi) = 0 \;\forall \xi \in B_0^n \setminus \{0\}\}$, let $I_5 = \{(a, 2a) : a \in \mathbb{Z}_5\} \subseteq \mathbb{Z}_5^2$ (`5` vertices) and $H_3 = \{(a, b, 2a+3b) : a,b \in \mathbb{Z}_7\} \subseteq \mathbb{Z}_7^3$ (`49` vertices). Then there exist real dual multipliers $\lambda \in \mathbb{R}^{B_0^n \setminus \{0\}}$ such that
$$1 + \sum_{\xi \in B_0^n \setminus \{0\}} \lambda_\xi \chi_\xi(x) \ge \mathbf{1}_S(x) \quad \forall x \in \mathbb{Z}_q^n,$$
certifying $\max_{p \in P_n} p(S) = 1$, i.e., exact supporting hyperplanes $\langle p_S, p \rangle \le \|p_S\|_2^2$ (`1/5` on `I_5`, `1/49 = 7^{-2}` on `H_3`).

```lean
theorem flat_sup_hyperplane {q n : ℕ} (S : Finset (Fin n → ZMod q))
    (lam : (Fin n → ZMod q) → ℝ) (hB0 : ∀ ξ, ξ ∉ B0_nonzero q n → lam ξ = 0)
    (hdom : ∀ x, (if x ∈ S then (1 : ℝ) else 0) ≤ 1 + ∑ ξ, lam ξ * realChar ξ x)
    (p : (Fin n → ZMod q) → ℝ) (hp_nonneg : ∀ x, 0 ≤ p x) (hp_sum : ∑ x, p x = 1)
    (hp_B0 : ∀ ξ ∈ B0_nonzero q n, ∑ x, p x * realChar ξ x = 0) :
    ∑ x ∈ S, p x ≤ 1
```

---

## 9. `M43-B` — Exact Analytic Kronecker `odd-F_1` Dual Theorem for `H_9^k`

**Source:** Move 43B (`m43b_h9_pow4_oddf1_and_b49_out.json`)

**Statement:**
Let $H_0, H_1' \in \mathbb{R}^{9 \times 9}$ be the Lovász and Schrijver dual handle matrices of $H_9$:
- $H_0 \succeq J_9$, $H_0[u,u] \le \vartheta(H_9)$, $H_0[\overline{E}(H_9)] = 0$, and **entrywise $H_0[u,w] > 0$ on $\mathrm{diag} \cup E(H_9)$** (verified: $\min H_0[\mathrm{diag}\cup E] = 0.065580 > 0$).
- $H_1' \succeq J_9$, $H_1'[u,u] \le \vartheta'(H_9)$, $H_1'[\overline{E}(H_9) \setminus F_1] = 0$, and $H_1'[F_1] < 0$ (verified: $H_1'[1,4] = -0.178818$).

For every $k \ge 1$, define
$$M_k\!\left(\tfrac{1}{k}\right) := \frac{1}{k} \sum_{j=0}^{k-1} H_0^{\otimes j} \otimes H_1' \otimes H_0^{\otimes (k-1-j)}.$$
Then:
1. **PSD dominance:** Since $A \succeq J_m$ and $B \succeq J_n$ imply $A \otimes B \succeq J_{mn}$ (Schur/tensor monotonicity of PSD cones), every summand satisfies $\succeq J_{9^k}$, hence $M_k(1/k) \succeq J_{9^k}$ identically for ALL $k \ge 1$.
2. **Exact `odd-F_1` sparsity & sign:** For every $(u,w) \in \overline{E}(H_9^{\boxtimes k}) \setminus \mathrm{odd}\text{-}F_1$, $M_k(1/k)[u,w] = 0$; for every $(u,w) \in \mathrm{odd}\text{-}F_1$ with $w_f = 1$, $M_k(1/k)[u,w] = \frac{1}{k} H_1'[F_1] \prod_{r\neq j} H_0[u_r,w_r] < 0$ (using $H_0[\mathrm{diag}\cup E] > 0$).
3. **Diagonal upper bound:** $\max_u M_k(1/k)[u,u] = \vartheta(H_9)^k - (\vartheta(H_9) - \vartheta'(H_9))\vartheta(H_9)^{k-1}$, hence
   $$\vartheta'_{\mathrm{odd}\text{-}F_1}(H_9^{\boxtimes k})^{1/k} \le \vartheta(H_9) \cdot \left(1 - \frac{\vartheta(H_9) - \vartheta'(H_9)}{\vartheta(H_9)}\right)^{1/k},$$
   with $k(\vartheta(H_9) - \mathrm{rt}_k) \searrow \vartheta(H_9) - \vartheta'(H_9) \approx 0.005020$ monotonically as $k \to \infty$.

```lean
theorem h9_kron_avg_psd {k : ℕ} (hk : 1 ≤ k) (H0 H1 : Matrix (Fin 9) (Fin 9) ℝ)
    (h0_psd : (H0 - Matrix.of fun _ _ => (1 : ℝ)).PosSemidef)
    (h1_psd : (H1 - Matrix.of fun _ _ => (1 : ℝ)).PosSemidef) :
    ((k : ℝ)⁻¹ • ∑ j : Fin k, kronSingle H0 H1 j - Matrix.of fun _ _ => (1 : ℝ)).PosSemidef
```
