# Chair T1 — Algebraic & Operator-Algebraic Diagnosis & Proposals (Convocation 6)

- **Chair:** T1 (Algebraic & Operator-Algebraic Theorist)
- **Date:** 2026-12-24
- **Target:** Unrestricted asymptotic Shannon capacity $\Theta(C_7) \in [3.258840066218353,\; 3.3176672073940954]$
- **Corridor impact:** Structural diagnosis + one proved exact theorem (`T1-1a`, zero Connes assumption) + two falsifiable mechanisms (`T1-1`, `T1-2`). Certified corridor unchanged.

---

## 1. Paradox 3 Verdict — Why `pal4` & `4IS` Are Inert on $\overline{C_7}^{\boxtimes 2}$ and What the `4.0171` Plateau Actually Means

### 1.1 Exact Catch: Move 18's `pal4 = 16.31%` Commutative Control Is a Duplicate-Row Artifact

Direct check against `move12_tracial_sos_anatomy.py`'s canonicalizers on all 24 non-neighbors $a \in \overline{N}(0)$ of $\overline{C_7}^{\boxtimes 2}$:
- `canon_comm((0, a, 0, a)) == canon_comm((0, a))`: **`True` for all `24/24`** (because $\operatorname{frozenset}\{0, a, 0, a\} = \operatorname{frozenset}\{0, a\}$).
- `canon_tracial((0, a, 0, a)) == canon_tracial((0, a))`: **`False` for all `24/24`**.

In `Cbar_7^2 | T2_3IS_8_pal4_las` (`comm = True`), `pal4` adds **zero** new variables or constraints (`n_vars = 20` unchanged); it literally duplicates the `deg2_X0Xa` basis block. SCS's minimum-norm dual splits the `deg2` dual weight identically 50/50:
- `T2_3IS_8_pal4_las`: `deg2_X0Xa = 0.16322` + `pal4_X0XaX0Xa = 0.16308` = **`0.32630`**
- `T2_3IS_30_las` (no `pal4`): `deg2_X0Xa` = **`0.32747`**

Hence the apparent `0.20%` vs `16.31%` contrast is an artifact of duplicate-row splitting in `canon_comm`, **not** a commutative power of `pal4`.

### 1.2 First-Principles $C^*$-Algebraic Diagnosis of `pal4` Inertness (`0.006%–0.20%`) and `delta_comm`

Let $P = X_0$ and $Q = X_a$ be projections in a tracial unital $C^*$-algebra $(\mathcal{M}, \tau)$. Using $P^* = P = P^2$, $Q^* = Q = Q^2$, and traciality:
$$\|[X_0, X_a]\|_2^2 = \tau\bigl((PQ - QP)^*(PQ - QP)\bigr) = 2\bigl(\tau(PQ) - \tau(PQPQ)\bigr) = 2\,\delta_{\mathrm{comm}}(a) \ge 0.$$

By **Halmos's Two-Projections Theorem**, the universal $C^*$-algebra $C^*(P, Q) \cong C^*(\mathbb{Z}_2 * \mathbb{Z}_2)$ decomposes as a direct integral over angle parameter $c = \cos^2\theta \in [0, 1]$ of $2 \times 2$ blocks $P(\theta) = \mathrm{diag}(1,0)$, $Q(\theta) = \begin{pmatrix} c & \sqrt{c(1-c)} \\ \sqrt{c(1-c)} & 1-c \end{pmatrix}$ (plus four trivial 1D blocks), yielding:
$$\tau\bigl((PQ)^k\bigr) = \mu_0 + \int_0^1 c^k\, d\nu(c) \qquad (k = 1, 2, 3, \dots).$$

1. **Why `pal4 = (0, a, 0, a)` cannot shrink `delta_comm`:**
   - The length-3 palindrome **`pal3 = (0, a, 0)`** has $\langle (0,), (0,a,0) \rangle = \tau(PQ)$ and $\|(0,a,0)\|_2^2 = \tau((PQ)^2)$, so `pal3` **already** constrains $\delta_{\mathrm{comm}}(a) = \tau(PQ) - \tau((PQ)^2)$ (confirmed in Move 18's own table: `pal3` absorbs **`15.87%`** trace in `T2_pal3_pal4` and **`9.21%`** in `T2_3IS_8_pal3_pal4`!).
   - Adding `pal4 = (0, a, 0, a)` only adds the cubic angle moment $\tau((PQ)^3) = \mu_0 + \int_0^1 c^3\, d\nu(c)$ (plus cross-products with `deg2`). For **any** pair moments satisfying $0 \le \tau((PQ)^2) \le \tau(PQ)$, a single Dirac mass at $c = r_a := \tau((PQ)^2)/\tau(PQ) \in [0, 1]$ with $\mu_0 = 0$ achieves $\tau((PQ)^3) = r_a^2 \tau(PQ) \ge 0$ automatically, making the single-pair Gram matrix PSD with zero constraint on $\delta_{\mathrm{comm}}(a)$.
2. **Even `pal3` barely moves the value (`4.05513 -> 4.05368`, `-0.00145`; `4.03554 -> 4.03616`), because the `T2_3IS_30` pseudo-moment is deeply Halmos-realizable and *more* non-commutative than `G_24`:**

| Orbit `a` (`\|O_a\|`) | `comm` $\tau(X_0 X_a)$ | `NC` $\tau(X_0 X_a)$ (`Δ%`) | `NC` $\tau((X_0 X_a)^2)$ | $r_a = \tau_4/\tau_2$ | Halmos $\theta_a$ | $\|[X_0, X_a]\|_2^2$ |
|---|---:|---:|---:|---:|---:|---:|
| `(0, 1)` (`4`) | `0.01574` | `0.01010` (`-35.8%`) | `0.00204` | **`0.202`** | `63.3°` | `0.01612` |
| `(1, 1)` (`4`) | `0.00758` | `0.00407` (`-46.3%`) | `0.00050` | **`0.123`** | `69.5°` | `0.00714` |
| `(1, 2)` (`8`) | `0.01062` | `0.01328` (`+25.0%`) | `0.00479` | **`0.361`** | `53.1°` | `0.01698` |
| `(1, 3)` (`8`) | `0.00833` | `0.01057` (`+26.9%`) | `0.00258` | **`0.244`** | `60.4°` | `0.01598` |

   - **Weighted mean Halmos ratio:** $\frac{\sum_a \tau((X_0 X_a)^2)}{\sum_a \tau(X_0 X_a)} = \frac{0.06912}{0.24748} = \mathbf{0.279}$ — *smaller* (more non-commuting!) than the genuine quantum realization `G_24` (`24` rays in $\mathbb{R}^4$, $\alpha=5 < \alpha_{\mathrm{fd}}=6$, non-edge $|\langle v_0, v_j\rangle|^2 \in \{0.5\times 6,\; 0.25\times 8\}$, mean $r_a = \mathbf{0.400}$).
   - **Global operator-sum identity already holds automatically:** For $\mathcal{O} := \sum_{v \in V} X_v$ and $\lambda = 4.017111$, $\operatorname{Var}_\tau(\mathcal{O}) = \lambda + 49\sum_a \tau(X_0 X_a) - \lambda^2 = \mathbf{0.00645} \approx 0$ (within SCS error). Thus the `T2_3IS_30` pseudo-moment already sits on the operator-scalar eigenspace $\mathcal{O} = \lambda I$ in $L^2(\tau)$.
   - **All degree-1 9-clique localizing inequalities already hold:** Checking all $K = K_1 \times K_2$ maximal cliques of $\overline{C_7}^{\boxtimes 2}$ not containing $0$ gives $\max_K \sum_{v \in K} \tau(X_0 X_v) = \mathbf{0.07332} < \tau(X_0) = \mathbf{0.08198}$ (`0` violations; worst $K = (0,2,5)\times(1,3,6)$ has 6 non-edges to $0$).

### 1.3 Why `4IS` Is Inert (`1.10%–2.06%`) and Paradox 3 Verdict

- **`4IS` coverage & non-commuting screening:** Move 18 included only `4–8` of **`105`** `4IS` orbits (`3.8%–7.6%`). Moreover, in a non-commutative algebra, $X_0 X_a X_b X_c X_d = 0$ only holds when $d \sim c$ or $d \sim 0$ (cyclic adjacency); $d \sim a$ or $d \sim b$ does **not** vanish because non-commuting letters sit between them.
- **Exact missing relations in `T2_3IS_30`:** Move 17's `T2_3IS_30` (`4.017111`, $d_{\min} \ge 59$) omitted **all** `loop` words ($X_0 X_a X_b$ with $b \sim 0$) and **all** `pal3` words ($X_0 X_a X_0$). Recall Move 16 already showed `T2_3IS_8_loop_8` shaved `-0.00268` (`4.03563 -> 4.03295`) — 7× more movement than `pal4` (`-0.00008`). Adding the exact identity $\sum_{a \in \overline{N}(0)} X_0 X_a X_0 = (\lambda - 1) X_0$ connects $\tau(X_0 X_b)$ directly to $\sum_{a \neq b} \tau(X_0 X_a X_0 X_b) = (\lambda - 2)\tau(X_0 X_b) + \delta_{\mathrm{comm}}(b)$ — a **4-letter cross-term with `a ~ b` allowed** (`X_0 X_a X_0 X_b \neq 0` even when $a \sim b$), which `T2_3IS_30` never constrains!
- **Paradox 3 verdict on $\alpha_{\mathrm{tr}}(\overline{C_7}^{\boxtimes 2}) > 4$:** **Undecided — and asymptotically irrelevant via Theorem `T1-1a` below.** Neither a finite-dimensional $d \ge 59$ witness nor a $\mathrm{II}_1$-factor gap is ruled out by `4.017111` (and `mean r_a = 0.279` leaves room for non-local packing, though `G_24` only works because $\mathbb{R}^4$ has orthogonal frames of size 4, whereas $\overline{C_7}^{\boxtimes 2}$ has $\omega = 9$ and `0` witnesses found for $d \le 30$). Crucially, by **Theorem `T1-1a`** below, even if $\alpha_{\mathrm{tr}}(\overline{C_7}^{\boxtimes 2}) = 4.017111 > 4$ were genuinely realized in a $\mathrm{II}_1$ factor, $\alpha_{\mathrm{tr}}(C_7^{\boxtimes 2}) \le 49 / 4.017111 = 12.198 > \vartheta(C_7)^2 = 11.0069$ — because $\alpha_{\mathrm{tr}}(\overline{C_7}^{\boxtimes n}) \le \vartheta(\overline{C_7})^n$ unconditionally. The `4.0171` gap is therefore a diagnostic for **non-commutative word-closure strength (`F14-C1`)**, **not** a shortcut around $\vartheta(C_7)$ via complement duality.

---

## 2. Proposal `T1-1` — Exact Tracial Tensor-Complement Duality Theorem & `loop`+`pal3`-Complete Growing-Degree $T_{d(n)}^{\mathrm{tr}}$ (`F14-C1` / `S2` / `S5`)

- **Scope tag:** `Unrestricted Theta(C_7) < vartheta` (via $\Theta(C_7) \le \Theta_{\mathrm{tr}}(C_7) < \vartheta(C_7)$). *(Explicit honesty note: Theorem `T1-1a` alone is a structural constraint $\Theta_{\mathrm{tr}}(C_7)\Theta_{\mathrm{tr}}(\overline{C_7}) \le 7$; crossing strictly below $\vartheta(C_7)$ requires growing-degree $T_{d(n)}^{\mathrm{tr}}(C_7^{\boxtimes n})^{1/n} < \vartheta(C_7)$.)*

### 2.1 Exact Mathematical Definition, Governing Theorem, and Proof

Let $A_G := C^*(\{X_v\}_{v\in V(G)} \mid X_v = X_v^* = X_v^2,\; X_u X_v = 0\ \forall u \sim_G v)$ be the universal unital projection $C^*$-algebra of $G$, and
$$\alpha_{\mathrm{tr}}(G) := \sup\Bigl\{\sum_{v\in V(G)} \tau(X_v) : (\mathcal{M}, \tau) \text{ tracial unital } C^*\text{-alg},\; \{X_v\} \text{ rep. of } A_G\Bigr\}, \qquad \Theta_{\mathrm{tr}}(G) := \lim_{n\to\infty} \alpha_{\mathrm{tr}}(G^{\boxtimes n})^{1/n}.$$

**Theorem `T1-1a` (Exact Tracial Tensor-Complement Duality — proved, zero Connes assumption):**
*For every finite graph $G$ and every finite vertex-transitive graph $H$,*
$$\alpha_{\mathrm{tr}}(G \boxtimes H) \cdot \alpha_{\mathrm{tr}}(\overline{H}) \le |V(H)| \cdot \alpha_{\mathrm{tr}}(G).$$
*In particular, taking $G = K_1$ gives $\alpha_{\mathrm{tr}}(H)\,\alpha_{\mathrm{tr}}(\overline{H}) \le |V(H)|$ and $\Theta_{\mathrm{tr}}(H)\,\Theta_{\mathrm{tr}}(\overline{H}) \le |V(H)|$ (for $C_7$: $\Theta_{\mathrm{tr}}(C_7)\,\Theta_{\mathrm{tr}}(\overline{C_7}) \le 7$).*

**Proof (5 lines):**
1. Fix any tracial representation $\{Z_{(u,v)}\} \subset (\mathcal{N}, \tau_{\mathcal{N}})$ of $A_{G\boxtimes H}$ and any tracial representation $\{P_v^{(0)}\} \subset (\mathcal{M}_0, \tau_0)$ of $A_{\overline{H}}$.
2. Form the $\operatorname{Aut}(H)$-averaged representation $P_v := \bigoplus_{\sigma \in \operatorname{Aut}(H)} P_{\sigma(v)}^{(0)}$ in $\mathcal{M} := \bigoplus_{\sigma \in \operatorname{Aut}(H)} \mathcal{M}_0$ with normalized trace $\tau_{\mathcal{M}} := \frac{1}{|\operatorname{Aut}(H)|}\sum_\sigma \tau_0$. Since $H$ is vertex-transitive, $\tau_{\mathcal{M}}(P_v) = \frac{1}{|V(H)|}\sum_{w\in V(H)} \tau_0(P_w^{(0)})$ is independent of $v$, and $P_v P_{v'} = 0$ for all $v \sim_{\overline{H}} v'$ (i.e. $v \not\simeq_H v'$).
3. In the minimal (spatial) $C^*$-tensor product $(\mathcal{N} \otimes_{\min} \mathcal{M}, \tau_{\mathcal{N}} \otimes \tau_{\mathcal{M}})$, define $Q_u := \sum_{v \in V(H)} Z_{(u,v)} \otimes P_v$.
4. **Projection & orthogonality:** $Q_u^* = Q_u$, and $Q_u^2 = \sum_{v,v'} Z_{(u,v)} Z_{(u,v')} \otimes P_v P_{v'} = \sum_v Z_{(u,v)} \otimes P_v = Q_u$ (if $v \sim_H v'$ then $(u,v) \sim_{G\boxtimes H} (u,v') \implies Z_{(u,v)}Z_{(u,v')}=0$; if $v \not\simeq_H v'$ then $P_v P_{v'}=0$). For $u \sim_G u'$, $Q_u Q_{u'} = \sum_{v,v'} Z_{(u,v)} Z_{(u',v')} \otimes P_v P_{v'} = 0$ (if $v \simeq_H v'$ then $(u,v)\sim_{G\boxtimes H}(u',v')$; if $v\not\simeq_H v'$ then $P_v P_{v'}=0$).
5. Hence $\{Q_u\}_{u\in V(G)}$ is a valid tracial representation of $A_G$, so $\tau_{\mathcal{M}}(P_0) \sum_{u,v} \tau_{\mathcal{N}}(Z_{(u,v)}) = \sum_u (\tau_{\mathcal{N}}\otimes\tau_{\mathcal{M}})(Q_u) \le \alpha_{\mathrm{tr}}(G)$. Taking suprema yields the theorem. $\square$

*(Remark on non-transitive $H$: the proof holds verbatim with $\min_{v \in V(H)} \tau_{\mathcal{M}}(P_v)$ in place of $\alpha_{\mathrm{tr}}(\overline{H})/|V(H)|$. Also note the classical consequence $\alpha_{\mathrm{tr}}(C_7^{\boxtimes n}) \le 7^n / \alpha_{\mathrm{tr}}(\overline{C_7}^{\boxtimes n})$ holds for all $n$.)*

**Governing `T1-1` attack (replacing `pal4` in `F14-C1`):**
Replace the Halmos-degenerate `pal4` / partial-`4IS` basis in growing-degree $T_{d(n)}^{\mathrm{tr}}$ with the **`loop`+`pal3`+`3IS` commutator-closed basis**:
$$\mathcal{B}_3^{\mathrm{loop}}(G) := \{(0)\} \cup \{(0,a) : a \in \overline{N}(0)\} \cup \{(0,a,0) : a \in \overline{N}(0)\} \cup \{(0,a,b) : a \in \overline{N}(0),\; b \in N(0)\setminus N(a)\} \cup \mathrm{3IS}(G),$$
paired with the **localizing operator identity** $\sum_{a \in \overline{N}(0)} X_0 X_a X_0 = (\lambda - 1) X_0$ (which links `deg2` to the `a ~ b` cross-words $X_0 X_a X_0 X_b$) and tested at `C_7^{\boxtimes n}` (`n = 2, 3`) and `Cbar_7^{\boxtimes 2}` against the `T1-1a` product bound $\alpha_{\mathrm{tr}}(G^{\boxtimes n}) \alpha_{\mathrm{tr}}(\overline{G}^{\boxtimes n}) \le |V(G)|^n$.

### 2.2 Broken Closed Bucket(s) & Hidden Assumption(s)

This escapes **Buckets 16, 38, and 39** (and Move 17–18's `0`-anchored `pal4`-only hypothesis) because it abandons submodular subspace-dimension rank (`B16`), operates on the non-commutative universal graph $C^*$-algebra $A_G$ with growing word length $d(n)$ rather than any finite-dimensional cone sandwich $CP_n \subseteq K_n \subseteq S_+^n$ or $S_+^n \subseteq K_n$ (`B38`) or finite positive-map cone (`B39`), and activates the `a ~ b` cross-term $X_0 X_a X_0 X_b$ via `loop` + `pal3` instead of the Halmos-cubic-degenerate `pal4` word.

### 2.3 Prior-Art Query Receipts

- `atlas_query.py --search "alpha_tr tensor complement"` → `0 bucket(s), 0 open seam(s)`.
- `atlas_query.py --search "projective rank"` → `0 bucket(s), 0 open seam(s)`.
- `atlas_query.py --search "tracial"` → Bucket 49 + `S1, S2, S4, S6` (none state Theorem `T1-1a` or its `loop`+`pal3` coupling).
- `archive_search.py "Q_u = sum Z_(u,v) otimes P_v"` → `8 hits` (unrelated: `CS41-Opi4`, `Q_U`, `G22`, `r3_dual_prover`); zero hits for the tensor-complement proof.
- `archive_search.py "alpha_tr complement duality 7^n"` → `8 hits` (`W1-OPALG-01/02`, `S34-T2.B3`, `R33-1`); zero hits for $\alpha_{\mathrm{tr}}(G\boxtimes H)\alpha_{\mathrm{tr}}(\overline{H}) \le |V(H)|\alpha_{\mathrm{tr}}(G)$.
- `archive_search.py "F14-C1 growing-degree tracial SOS"` → `8 hits` (`Move 12`, `Convocation 5`, `LEDGER.md`); confirms `F14-C1` is the active unsealed seam without `T1-1a` or the `pal4`-duplicate diagnosis.

### 2.4 Sharpest Weakest-Lemma Falsifier (`< 10 s` locally) + Calibration Quartet

1. **Calibration Quartet check of `T1-1a`** (verified in `< 2 s` locally; `W32.3` window preserved because $\alpha_{\mathrm{tr}} \le \vartheta$):
   - `C_5`: $\alpha_{\mathrm{tr}}(C_5)\alpha_{\mathrm{tr}}(C_5) = 2\cdot 2 = 4 \le 5$ (PASS; $\vartheta = \sqrt{5}$).
   - `C_5^2`: $5 \cdot 5 = 25 \le 25$ (EXACT!).
   - `C_7` / `Cbar_7`: $3 \cdot 2 = 6 \le 7$ (PASS; $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$).
   - `C_7^2` / `Cbar_7^2`: $\le 10.063514 \times 4.017111 = 40.4263 \le 49$ (PASS).
   - `G_27` / `Gbar_27` (Schläfli): $7 \cdot 3 = 21 \le 27$ (PASS; $\vartheta(G_{27}) = 9$, $\vartheta(\overline{G_{27}}) = 3$).
   - `P_6` / `Pbar_6` (`3`-clique cover $\{0,1\},\{2,3\},\{4,5\}$ gives exact uniform $\tau(P_v) = 1/3$ for all $v$): $3 \cdot 2 = 6 \le 6$ (EXACT!).
   - `H_8` (`Paley(17)`, vertex-transitive): satisfies `T1-1a` directly; pinch `3.301694` untouched.
2. **Weakest-lemma falsifier for the `loop`+`pal3` ansatz (`< 10 s` locally):**
   - Run `C_5^2` (`m <= 50`), `C_7` (`m = 21`), `Cbar_7`, and `Cbar_7^2 | T2_pal3_loop_8` (no `3IS`, `m <= 97`, local or `wick`) checking whether `pal3` + `loop` beats `T2_pal3` (`4.0537`) strictly more than `T2_3IS_8_pal4` (`4.0355` vs `4.0356`). **Kill criterion on the `loop`+`pal3` ansatz:** if adding *all* `loop` + `pal3` words to `T2_3IS_30` on `Cbar_7^2` (on `wick`) moves `4.017111` by `< 0.002` AND leaves `delta_comm > 0.005` on all 4 orbits, then `T_3^{\mathrm{tr}}(\overline{C_7}^2)` genuinely plateaus above `4.01`, pivoting `F14-C1` directly to testing `alpha_tr(Cbar_7^2) > 4` vs degree-4 non-`0`-anchored (`X_a X_b - X_b X_a` commutator-sector) basis words.
   - *(Note: Also screened and killed $\Phi_{\mathrm{psd}}(G) := \min\{\mathrm{rank}_{\mathrm{psd}}(M) : M \ge 0,\; M_{vv} > 0,\; M_{uv} = 0\ \forall u\not\simeq_G v\}$ via a 2-line exact proof: $\operatorname{Tr}(U_u V_v)=0 \implies \mathrm{range}(U_u)\perp\mathrm{range}(V_v)$, so picking $x_v\in\mathrm{range}(U_v), y_v\in\mathrm{range}(V_v)$ with $\langle x_v,y_v\rangle\neq 0$ yields $M'_{uv}=\langle x_u,y_v\rangle$ of rank $\le r$, proving $\Phi_{\mathrm{psd}}(G) \equiv \mathrm{minrk}_{\mathbb{C}}(G)$, which collapses back into Bucket 16.)*

---

## 3. Proposal `T1-2` — Exact 2-Block Synchronous Tracial-PVM Duality `(Z_a, Y_1)` Restricted to the $u_1$-Face $\mathcal{P}_n$ (`S2 × S1` Cross-Angle)

- **Scope tag:** `Unrestricted Theta(C_7) < vartheta` (via $\Theta(C_7) \le \Theta_{qc}(C_7) < \vartheta(C_7)$, OR a new exact $u_1$-face tracial collision inequality strictly stronger than $R_\varphi$ in `S1`).

### 3.1 Exact Mathematical Definition & Governing Inequality

Move 2 (`S2_COLLAPSE`) showed that the exact-$\mathbb{Q}$ 6-block 3-color tracial NPA-2 refutations of $k=11$ on $C_7^{\boxtimes 2}$ (`exp206`) and $k=36$ on $C_7^{\boxtimes 3}$ (`exp211`) have **`Z_b = Y_2 = Y_3 = Y_4 = 0`** (`<= 4.0e-9`) and **all free 3-color $t$-coefficients identically `0` in $\mathbb{Q}$** (`35/35` at $d=2$, `406/406` at $d=3$).

Setting $Z_b = Y_2 = Y_3 = Y_4 = 0$ directly in `exp206_rationalize_alphaq_c7sq_10.py` (lines 118–137) collapses the **entire** exact-$\mathbb{Q}$ proof of $\alpha_{qc}(C_7^{\boxtimes d}) < \vartheta(C_7^{\boxtimes d})$ to **just two PSD blocks** $(Z_a \in \mathbb{S}_+^N,\; Y_1 \in \mathbb{S}_+^m)$ ($N = 7^d$, $m = |W| = |V| - \deg - 1$) plus scalars $(\lambda_{\mathrm{sum}} \in \mathbb{R},\; \lambda_{\mathrm{row}} \in \mathbb{R}^{n_p})$:
$$\begin{aligned}
\frac{1}{N}\bigl(\operatorname{Tr}(Z_a) + \lambda_{\mathrm{sum}}\bigr) &= -1, \\
(k - 2)\,M_T(Y_1) - R_{T,u}^\top \lambda_{\mathrm{row}} &= 0 \qquad (\text{all } n_t \text{ free 3-color orbits!}), \\
(k - 1)\,A_P(Z_a) + M_D(Y_1) - \lambda_{\mathrm{sum}}\,p_{\mathrm{counts}} + R_{D,u}^\top \lambda_{\mathrm{row}} &\le -\varepsilon \qquad (\varepsilon > 0), \\
Z_a \succeq \varepsilon I_N,\qquad Y_1 &\succeq \varepsilon I_m.
\end{aligned}$$

Here $M_D$ embeds the pairwise non-edge distribution $p(u) := \frac{1}{k(k-1)}\sum_{i\neq j}\tau(E_{i,0} E_{j,u})$ into the diagonal/margin of the 3-color Gram matrix $Y_1$ (without enforcing $T(u,v) \ge 0$!), $R_{T,u}, R_{D,u}$ enforce the synchronous PVM row-sum identity $\sum_{v \in W} T(u,v) = p(u)$, and $A_P(Z_a)$ enforces the Fourier PSD bound $\hat{p}(\omega) \ge -\frac{1}{k-1}$ for all $\omega \in \mathbb{Z}_7^d \setminus \{0\}$.

**Governing `S2 × S1` fusion inequality:**
Restrict $p$ to the **$u_1$-face** $\mathcal{P}_d := \{p \ge 0,\; \sum_{u \in W} p(u) = 1,\; \hat{p}|_{B_0 \setminus \{0\}} = 0\}$ (where $B_0$ is the optimal Lovász stopband of $C_7^{\boxtimes d}$, so $p$ represents any $(u_1)$-face distribution in Seam `S1`). On $\mathcal{P}_d$, the 1-color constraint $\hat{p}(\omega) = 0 \ge -\frac{1}{k-1}$ is **automatically satisfied** on $B_0 \setminus \{0\}$, so we optimize the **pure 2-block tracial collision functional**:
$$\mathcal{K}_{\mathrm{tr}}^{(d)}(p) := \inf\Bigl\{\,\sum_{u \in W} \frac{p(u)}{p_{\mathrm{counts}}[u]} \bigl[(k-1)A_P(Z_a) + M_D(Y_1) + R_{D,u}^\top \lambda_{\mathrm{row}}\bigr]_u \;:\; Z_a, Y_1 \succeq 0,\; \mathrm{Tr}(Z_a) + \lambda_{\mathrm{sum}} = -N,\; (k-2)M_T(Y_1) = R_{T,u}^\top \lambda_{\mathrm{row}}\,\Bigr\}$$
(evaluated at $k = \lceil (\vartheta - \varepsilon)^d \rceil$, where $\sum_{u \in W} p(u) = 1$) and define the induced **$u_1$-face feasibility gap** $G_{\mathrm{tr}}(p) := \lambda_{\mathrm{sum}} - \mathcal{K}_{\mathrm{tr}}^{(d)}(p)$ (since `coeff_p <= -eps` enforces $\mathcal{K}_{\mathrm{tr}}^{(d)}(p) < \lambda_{\mathrm{sum}}$, finding $G_{\mathrm{tr}}(p) > 0$ certifies that $p$ admits **no** synchronous 3-color tracial PVM completion at size $k$!).

### 3.2 Broken Closed Bucket(s) & Hidden Assumption(s)

This escapes **Bucket 45** (`R_full, R_J, R_2, Gibbs-CE, SDPI`) because it replaces classical 2-replica collision functionals on $\mathcal{P}_d$ with the **non-commutative 3-color synchronous PVM Gram cone** $Y_1 \succeq 0$ (dropping entrywise $T \ge 0$ while keeping exact row-sum coupling $\lambda_{\mathrm{row}}$), and escapes **Bucket 27 / Bucket 44**'s uncoupled `F_del` conditioning kills because synchronous 3-color PVM trace identities impose exact global operator constraints (`coeff_t == 0` with `Z_b = Y_2 = Y_3 = Y_4 = 0`, verified in exact $\mathbb{Q}$ in Bucket 49).

### 3.3 Prior-Art Query Receipts

- `atlas_query.py --search "synchronous PVM u1-face"` → `0 bucket(s), 0 open seam(s)`.
- `archive_search.py "exp206 R_phi u1-face tracial collision"` → `8 hits` (`SYNTHESIS_PLAYBOOK.md` §3 lists `S2 × S1` as an **untried cross-angle hook**; `Convocation 5` / `01_T1_structural_algebraic.md` proposed an un-collapsed `S3`-symmetric 3-point `G_1` obstruction, and `02_T2_analytic_entropic.md` proposed a `lam_row`-enforced 3-replica hybrid; **neither** uses Move 2's exact 2-block collapse `Z_b = Y_2 = Y_3 = Y_4 = 0` or tests Kronecker/direct-sum lifting of `(Z_a, Y_1)` directly against $R_\varphi$ on $\mathcal{P}_d$).

### 3.4 Sharpest Weakest-Lemma Falsifier (`< 10 s` locally) + Calibration Quartet

1. **Calibration Quartet & zero-hidden-classicality check (`< 5 s` locally):**
   - Run the reduced 2-block `(Z_a, Y_1)` SDP on:
     - `C_5` (`k=3`: must refute), `C_5^2` (`k=6`: must refute; `k=5`: must be feasible — Gate `G1`).
     - `C_7` (`k=4`: must refute), `C_7^2` (`k=11`: must match `exp206`'s exact refutation!).
     - `G_24` (`24` rays in $\mathbb{R}^4$, $\alpha=5 < \alpha_q=6$, `k=6`: must be **FEASIBLE**, proving zero hidden classicality!).
     - `G_27` (`k=8`: check vs `alpha_q = 7.000155 < 9`), `P_6` (`k=4`: must refute, `k=3`: feasible).
     - `H_8` (`Paley(17)`): must not refute $\alpha(H_8)$ (and note `alpha_qc(H_8) <= vartheta(H_8)` automatically preserves `H_8 <= C_7` pinch `3.301694`).
     - `W32.3`: verify `Cbar_7^2` at `k=5` is refuted (`alpha_qc(Cbar_7^2) = 4`), confirming no overkill on $\overline{C_7}$.
2. **Sharpest weakest-lemma falsifier for `d`-asymptotic scaling (`< 10 s` locally):**
   - Evaluate the 2-block `(Z_a, Y_1)` SDP **restricted to `p in P_2` and `p in P_3`** (`d=2, 3` $u_1$-face vertices, e.g. `H` where $R_\varphi(H) = 0.15249 > 0$ at $d=3$):
     - **Pass / green light:** If $(Z_a, Y_1)$ yields a strictly positive margin on `P_3` at $k = 36$ (and stronger/orthogonal to $R_\varphi$), extract the **explicit low-rank structure** of $Y_1^{(2)}$ and $Y_1^{(3)}$ (remember Move 2 gave `r_{2->3} = 0.414179 < 3/7 = 0.428571`) and test the `d = 2 -> 3` **Kronecker-product ansatz** $Y_1^{(3)} \approx Y_1^{(2)} \otimes Y_1^{(1)}$ for an analytic $d$-inductive certificate!
     - **Clean kill:** If the 2-block `(Z_a, Y_1)` SDP **is feasible on `P_2` at $k = 11$** (meaning the $u_1$-face restriction alone does NOT capture `exp206`'s refutation, which depended on the non-`B_0` stopband modes via `Z_a`!), OR if the relative deficit ratio `def(d+1)/def(d)` stays below `3/7` (matching Move 2's `r_{2->3} = 0.414179 < 0.428571`) and extrapolates below the margin needed to beat $k = \lceil\vartheta(C_7)^d\rceil$, then the 2-block `S2 × S1` lifting ansatz is killed immediately without spending remote `wick` compute.
