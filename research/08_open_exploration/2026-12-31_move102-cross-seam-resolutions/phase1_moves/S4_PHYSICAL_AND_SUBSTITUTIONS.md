# S4 Structural Synthesis: `B131` Physical Coloring, `LOCAL_CHECKS`, `G113`, and `Q_H`

**Campaign:** Move 102 (`2026-12-31_move102-cross-seam-resolutions`) · **Seam:** S4 (Equality, $\Theta = \vartheta$)
**Source Baseline:** `84bc825a4915a4e833f9c85c69a21ebd764bb607` (`main`)
**Builds on:** [`BOUNDARY.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/BOUNDARY.md), [`LOCAL_CHECKS.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LOCAL_CHECKS.md), [`G113.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/G113.md), [`RESET.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/RESET.md)
**Independent Verifier:** [`checks/check_s4_local_and_g113.py`](../checks/check_s4_local_and_g113.py)

---

## 1. Prior-Art & Broken Assumptions

- **Prior-Art Hits:** `B131`, `B143`, `B158` (`ORIENTATION.md`), `B160`–`B165`; `B56`, `B104`–`B106`, `B109`, `MELODY.md`; `OCEAN_SLOTS.md` ($372^{1/5}$ ceiling), `OCEAN_HULL.md` (`3.258858884021`), `G113`–`G115`, `PHASE_ROWS.md`, `PHASE_TREES.md`.
- **Broken Assumptions:**
  1. **S4A (`B131` / `RESET.md`):** Drops whole-fiber assumptions AND drops `B165`'s small-set expansion / local tree-likeness.
  2. **S4A (`LOCAL_CHECKS.md`):** Drops shared check spaces ($V_x = V$), allowing vertex-dependent 2-dim checks $\langle h, b_D \rangle$ across components $D$ of $G_h$.
  3. **S4B (`G113` / `Q_H`):** Drops `cover372.txt`, $\le 4$ signed lines (`FLIPS.md`), and $\le 6$ deletions (`G115.md`).
- **One-Way Discipline:** Closures of specific S4 ansätze (`B131` Regimes I–II, `G115` $d \le 8$, `Q_H^2 \boxtimes \overline{C_7} \le 49 < 53$, `Q_H \boxtimes \overline{C_7} = 9`) do **not** bound $\Theta(C_7)$ from above.

---

## 2. `B131` Physical Coloring (`RESET.md` vs `B165`)

1. **Reverse-Complement Surplus & Type Balance (`proved (written)`, audited):** For $f: \mathbb{F}_7^{3m} \to \mathbb{F}_7^k$ with $k - \rho m = o(m)$ ($\rho = 3\log(7)/\log(T) - 3 \approx 1.8677695$), $\alpha_{\mathrm{phys}}(f) \le 7^{3m} T^{k - h(M\setminus U) - \rho|U|}$ forces $h(W) \le \rho|W| + o(m)$ everywhere. Combined with `B131`'s socket bound $h(W) \le 2|W \cap M_2| + \frac{5}{3}|W \cap M_{5/3}|$, any unbalanced dense non-expanding block is **killed** ($\alpha_{\mathrm{phys}} \le 7^{3m} e^{-\Omega(m)}$).
2. **Exact Regime Split for Block-Split `B131` (`proved (written)`, audited):** Splitting $M = B_1 \sqcup \dots \sqcup B_q$ into balanced locally tree-like `B131` blocks of size $m' = m/q$ breaks small-set expansion while preserving $h(U) \ge (1+21/704)|U| - o(m)$ and $h(W) \le \rho|W| + o(m)$:
   - **Regime I ($q = O(1)$ or any expanding block $|B_1| = \Omega(m), |\partial(B_1)| = o(m)$) — KILLED (`proved (written)`):** 4-clique cover $\{\{0,1\},\{2,3\},\{4,5\},\{6\}\}$ on $\partial(B_1)$ gives $\alpha_{\mathrm{phys}}(f) \le 7^{3(m-|B_1|)} 4^{|\partial(B_1)|} \alpha(G_{\mathrm{phys}}(f_{\mathrm{in}}(B_1))) = 7^{3m} e^{-\Omega(m)}$.
   - **Regime II ($m' = O(1), q = \Omega(m)$, dropping local trees) — KILLED (`proved (written)`):** Irrationality of $\rho$ ($T$'s Galois conjugates $\approx 3.318, 1.274, -11.592$ prevent $T^b = 7^a$) forces $\rho m_j - k_j \ge \delta(M_0) > 0$ per balanced bounded block, so $\alpha(\boxtimes_j G_j) \le \prod_j \vartheta(G_j) = 7^{3m} e^{-\Omega(m)}$.
   - **Regime III ($q \to \infty$ AND $m' = m/q \to \infty$) — `open / first missing implication`:** `B165` supplies only single-block decay $\alpha(G_1) \le 7^{3m'} e^{-cm'}$, not tensor-power decay $\Theta(G_1) \le 7^{3m'} e^{-c'm'}$.
3. **Dropping 5-Port Tree-Likeness (`f = H A^m`) (`proved (written)`, audited):**
   - **Prop A5:** $r$ conflicts $d^{(j)} \in J^{3m}\setminus\{0\}$ with disjoint board supports and disjoint output row supports embed $C_7^{\boxtimes r}$ into every coset, forcing $\alpha_{\mathrm{phys}} \le 7^{3m}(T/7)^r$.
   - **No small zero-edge base:** Irrationality of $\rho$ and $k_0/m_0 \le 13/7 < \rho$ for $m_0 \le 7$ exclude zero-edge bases below $(m_0, k_0) = (8, 15)$.

---

## 3. `LOCAL_CHECKS.md` Vertex-Dependent 2-Dim Checks & `CYCLES.md`

1. **Exact Forbidden Graph & Sidon Threshold (`proved (written)` + `computer-assisted (exact)`):**
   - On $Q = \mathbb{F}_7^2$, $\pi(J^3 \setminus \{0\})$ partitions into $B_0 = \{-1,0,1\}^2 \setminus \{(0,0)\}$ ($\nu=0$, size $8$), $B_{+1} = \{4,5,6\} \times \{3,4,5\}$ ($\nu=+1$, size $9$), and $B_{-1} = \{1,2,3\} \times \{2,3,4\}$ ($\nu=-1$, size $9$). Thus $\alpha(Q_{\nu=0}) = 10 = \alpha(C_7^2)$ and $\alpha(G_Q) = 4$.
   - For $h = (1,\dots,1)$, a single global $b$ detects all nonzero shifts in $\ker h \cap \{-1,0,1\}^n$ for $n=2,3,4$ ($b=(0,1,2,4)$ Sidon at $n=4$), failing first at $n=5$ (`25` canonical shifts).
2. **`Thm B2` — Holonomy Breaks $\chi(D) \le 7$ (`proved (written)` + exact check):**
   Triangle $T_\Delta = \{(0,0),(4,5),(2,3)\} \subset Q$ has $\nu = +1$ on all 3 directed edges (holonomy $+3 \not\equiv 0 \pmod 7$). At $n=3, h=(1,0,0)$, $D = \{(0,0)\} \times T_\Delta^2$ is an induced $K_9$ component of $G_h$ with $|\mathcal{B}_D| = 168$ ($b_D = (0,1,2) \in \mathcal{B}_D$), proving $\chi(D) = 9 > 7$.
3. **`Thm B4` — Explicit $S_9 \subseteq Q^9$ Beating $T^n, L, P, P_{\max}, J$ and $a=1$ Extraction (`proved (written)` + exact check):**
   - Using 4-IS $W_1 = \{(4,5),(6,5),(6,3),(1,4)\}$ (universal neighbor $(0,0) \in Q$) and star-of-triangles gadgets $D_u \subseteq Q^{r+s}$ ($\sigma_u \in \{\pm 1\}^r$ negating $T_\Delta$ coords for $u \in W_1^{m_1}$, $r = \lfloor \delta n \rfloor \ge 25$): $|S_n| = \Theta(4^{(1-\delta)n}) \gg T^n$ for $\delta \in (0, 1 - \log_4 \vartheta_7) \approx (0, 0.134915)$; $L, P, P_{\max}, J$ are all $e^{-\Omega(n)} |S_n|$; $|U_{D_u}| = \frac{6}{7} 2^r(1+o(1)) = \exp(\Omega(n))$ for $a=1$ simple triangles; $b_{\mathrm{tri}} \in \mathbb{F}_7^* \sigma_u$ pinned for $r \ge 25$.
   - **Exact Verification (`check_s4_local_and_g113.py`):** Explicit $S_9 \subseteq Q^9$ ($m_1=2, r=4, s=2$, pinned coord $0$) has `496` vertices, `122,760` pairs, `0` zero-shift edges, `0` cross-edges, `45` edges (`15` triangles) per component, all detected by $\langle h, b_u \rangle$.
   - **Refuted Subspace Candidate:** $D_Q$ is $\pm 1$-invariant but NOT $\mathbb{F}_7^*$-invariant; `20,000` checks yielded `0` linear 343-subspaces in $Q^4$.

**First Missing Implication (`LOCAL_CHECKS.md`, `open`):** Isolating the holonomy gadget on $r = \delta n$ coordinates incurs a $t^{-\delta n}$ rate penalty relative to $t^n = (T^3/7)^n$. Reaching $t^{n-o(n)}$ requires coupling $\Omega(n)$ holonomy triangles directly into full-rate coordinates.

---

## 4. `G113` Non-372 Substitutions & `Q_H` Gates

1. **Universal $C_7$-Homomorphism Bound (`proved (written)`):** For every graph $G$, $\alpha(G \boxtimes \overline{C_7}) \le \lfloor \frac{7}{3} \alpha(G) \rfloor$.
2. **Exact Deletion Threshold $d \ge 9$ (`proved (written)` + exact check):** Deleting $d$ words from a 367-seed and inserting $F \subseteq G_{\mathrm{avail}} \boxtimes \overline{C_7}$ requires $|F| > \frac{7}{t_0}(d + t_0^5 - 367) \approx 2.147991 d + 1.202027$ (at Ocean $t_0 \approx 3.258859$) while $|F| \le \lfloor 7d/3 \rfloor$. Thus $d \le 8$ is unconditionally impossible ($18 < 18.386$), and $d = 9$ ($21 > 20.534$) is the first threshold. Clustered $d \in \{9, 10, 12\}$ deletions from `I_367` all saturated $|F| = 2d$ (`18, 20, 24`, short of `21, 23, 27`).
3. **14 Signed Lines & Multi-Axis Fiber Theorem (`proved (written)` + exact check):**
   - Exhaustive backtracking confirms $\alpha(C_7 \boxtimes \overline{C_7}) = 7$, with all 14 size-7 IS uniquely the signed lines $y \equiv \pm u + c \pmod 7$.
   - Any IS $I \subseteq C_7^k$ with $m$ pairwise disjoint 3-point coordinate fibers (mixed axes allowed) gives $\Theta(C_7)^k \ge |I| + m(\Theta(C_7) - 3)$ (requiring $(367, m \ge 3)$ or $(366, m \ge 7)$ at $k=5$ to beat $t_0^5$). Exact verification on `d4_M108.txt` (`108` words) and `d5_M367.txt` (`367` words) yields `0` 3-point coordinate fibers in both.
4. **`Q_H` (`49v`) Gates (`computer-assisted (exact)` + `proved (written)`):**
   - Exact `wick` CP-SAT: $\alpha(Q_H \boxtimes \overline{C_7}) = 9$ and $\alpha(Q_{\mathrm{melody}} \boxtimes \overline{C_7}) = 9$ (`OPTIMAL`).
   - $Q_H^2 \boxtimes \overline{C_7}$ is **DEAD** ($\le \lfloor 7 \cdot 21 / 3 \rfloor = 49 < 53$).
   - $C_7^2 \boxtimes Q_H \boxtimes \overline{C_7}$ sits on a $+1$ knife-edge (needs $\alpha(C_7^2 \boxtimes Q_H) \ge 49$ vs Move 40B's $48$).
   - Twisted $\mathbb{Z}_7$-quotients $g_a: (x,u,y) \mapsto (x+a, u+1, y+1)$ on $C_7^4 \boxtimes \overline{C_7}/\langle g_a \rangle$ retain $\vartheta(\text{quotient}) = \vartheta(C_7)^3 = 36.517283$ across all 7 tested twists.
