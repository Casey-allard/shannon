# Move 109 Track 2 (`S3`) — Opus Theorem A ($C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell}$) & Non-Quantum 4-Tensors in $\Delta(\mathcal{T}_4)\setminus\mathcal{Q}$

> **Status Summary:** Track 2 executed exact and bounded product audits on `wick` CPU alongside two rounds of cross-family adversarial duels (`gemini-4-neon-high` $\times$ `claude-opus-5-5-high`, zero raw transcripts committed) and deterministic verification in [`checks/check_track2_strassen_g27.py`](../checks/check_track2_strassen_g27.py).
> - **Part (2a) — Opus Theorem A (`C_5^{2k} x G_{27}^\ell` vs $5^k \cdot 7^\ell$):** **Triply certified** exact $\alpha(C_5 \boxtimes G_{27}) = 13$ (`OPTIMAL`), **proved** $\alpha(C_5^{\boxtimes 2} \boxtimes G_{27}) \in [30, 32] < 35$, **proved** $\alpha(C_5^{\boxtimes 2} \boxtimes G_{27}^{\boxtimes 2}) \in [180, 215] < 245$ (and $< 5 \cdot 7^\ell$ for **all** $\ell \ge 1$), plus explicit `0`-conflict witnesses `C_5^3 \boxtimes G_{27} \ge 65` and `C_5^4 \boxtimes G_{27} \ge 150`. We prove **Spectral Equivalence** showing that proving the all-$k$ upper bound $\sup_k \Theta(C_5^{\boxtimes k} \boxtimes G_{27}) 5^{-k/2} \le 7$ is *logically equivalent* to proving $\exists\,\Phi \in \Delta(\mathcal{G})$ with $(\Phi(C_5)=\sqrt{5}, \Phi(G_{27})\le 7)$, and prove three all-$(k,\ell)$ dual no-gos showing no known classical dual (`minrk`/`H_f`, $\vartheta$/$\vartheta'$/LP, or product inertia $M_1 \otimes M_2$) can settle $k \to \infty$.
> - **Part (2b) — Non-Quantum 4-Tensors (`CR_{0,2}`, `Ref(Q)`, Krein $k=4$, Char-$\neq 2$):** Every concrete candidate tested fails the 16-check strict A3 Calibration Gauntlet (`proved`). We extend `Theorem K1'` to **all finite fields $\mathbb{F}_p$** via Farkas' Lemma (`Algebraic K1'`), prove **rank-$(3,3,3,3)$ rigidity** on $C_5$ (zero nullcone tensors), prove **every** symmetric circulant $T_{C_5}(a,b)$ is SL-semistable, extend universal clique-tensor restriction $\langle 3\rangle_4 \le T_{\mathrm{clq}}^{(4)}(C_5)$ and $\langle 4\rangle_4 \le T_{\mathrm{clq}}^{(4)}(C_7)$ to **$\mathbb{Z}$ and $\mathbb{F}_2$**, construct explicit concise $\mathrm{SL}_R^4$-nullcone witnesses `T4, T5, Opus_N1` proving `Class U` is non-empty at $R \in \{4,5\}$ (yet blocked by `Lemma E`'s edge-block floor $\ge 3.951 > \sqrt{5}$), and isolate the exact remaining open residual (`Class U` non-block-diagonal mismatched-rank clique-fitting 4-tensors).

---

## 0. Prior-Art Lookup & Broken Hidden Assumptions (`AGENTS.md` Rule 2)

1. **Prior-art queries executed:** `scripts/atlas_query.py --open-seams`, `scripts/atlas_query.py --search "G27 Haemers Strassen 4-tensor CR_02"`, and `scripts/archive_search.py` across:
   - **Stage 34 / 37 / 38 / 40 (`CR_{0,2}` / `Ref(Q)`):** `Thm 34-T2.3`, `Thm M2-4` (proving $\operatorname{pr}_{\overline{\mathbb{F}}}(T) \ge 4$ for every $\boxtimes$-sound 4-tensor of $C_7$), `Thm M2-5` (isolating `Ref(Q)` micro-crack at $m_{01} \ge 2, m_0 + m_1 + m_{02} + m_{03} \ge 2$), and Move 106 `Thms 3.1–3.3` (closing `IsSquare < 4` and `K(K1,K2,K3) <= 3` over all fields).
   - **Stage 41 (`Thm CS41-[G27]-Inertia`):** Proved $\alpha(G_{27}^{\boxtimes \ell}) \le \frac{7^\ell + 5^\ell}{2}$ via Cauchy interlacing on $(I - A_{G_{27}})^{\otimes \ell}$.
   - **Move 108 Track A (`TRACKA_STRASSEN_SPECTRUM.md`):** Proved **Opus Theorem A**, collapsed $H_\approx \ge R_{\mathrm{submod}}$, collapsed pointwise `CAT(0)` to Schrijver $\vartheta'$, and refuted Krein–Schur scaling ($\Omega(1.103^k)$ subcube fiber blowup, $p_k - q_k = 5^k < 6^k$).
2. **Broken assumptions targeted in Move 109 Track 2:**
   - *(2a)* Replace fixed-order `NPA_k`/`Las_k` relaxations on $G_{27}$ with direct finite-product exact certification (`C_5^k \boxtimes G_{27}^\ell`), symmetry-reduced orbital splitting (`W(E_6)`), and signed Hermitian product inertia ($M'_{C_5} = I_5 - \phi A_{C_5}$).
   - *(2b)* Replace diagonal/symmetric/semistable 4-tensor restrictions with vertex-mixing nullcone flags (`Class U`), non-diagonal `CR_{0,2}`, balanced $k=4$ $(+,+,-,-)$ Krein nuclear norms (where $e^{2t}e^{-2t} = 1$), and char-$\neq 2$ affine pole-excluding 4-tensor embeddings.

---

## 1. Mandatory 5-Line End-to-End Proof Skeletons

### 1.1 Part (2a) — Opus Theorem A Binary Witness / Dual Framework (`S3`)
1. Let $r_{k,\ell} := \big(\alpha(C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell}) / 5^k\big)^{1/\ell}$ and $\tau := \min\{\Phi(G_{27}) : \Phi \in \Delta(\mathcal{G}),\,\Phi(C_5)=\sqrt{5}\}$.
2. By Strassen–Zuiddam duality (`TRACKA_STRASSEN_SPECTRUM.md` Theorem A + Spectral Equivalence Theorem 1.1 below), $\sup_{k,\ell \ge 1} r_{k,\ell} = \tau$.
3. Exhibiting any verified zero-conflict independent set in $C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell}$ of size $> 5^k \cdot 7^\ell$ forces $\tau > 7$, **unconditionally proving** no $\Phi \in \Delta(\mathcal{G})$ has $(\Phi(C_5)=\sqrt{5}, \Phi(G_{27})\le 7)$.
4. Conversely, certifying $\tau \le 7$ requires constructing or proving existence of an asymptotic spectral point $\Phi \in \Delta(\mathcal{G})$ outside Lovász $\vartheta$ ($\vartheta(G_{27})=9$) and Haemers $H_f^{\mathbb{F}}$ ($H_f^{\mathbb{F}}(C_5)=2.5$).
5. Any such $\Phi$ passing the 16-check A3 Gauntlet with $\Phi(C_7) < 3.31766721$ immediately proves $\Theta(C_7) \le \Phi(C_7) < \vartheta(C_7)$ for all $n$.

### 1.2 Part (2b) — Non-Quantum 4-Tensor Spectral Points in $\Delta(\mathcal{T}_4)$ (`S3`)
1. Call $T \in (\mathbb{F}^V)^{\otimes 4}$ *clique-fitting* ($\boxtimes$-sound) for $G$ if $T_{vvvv}=1$ and $T_{i_0 i_1 i_2 i_3}=0$ whenever $\{i_0,i_1,i_2,i_3\}$ contains a distinct non-edge pair (weak independent-set vanishing is not $\boxtimes$-closed; see §3.1).
2. Then for every $n \ge 1$ and independent set $I \subseteq V(G^{\boxtimes n})$, restricting $T^{\otimes n}$ to $I^4$ yields $\langle |I| \rangle_4$, so $\alpha(G^{\boxtimes n}) \le Q_{\mathbb{F}}(T^{\otimes n})$.
3. For any point $\Phi \in \Delta(\mathcal{T}_4(\mathbb{F}))$ (such as CVZ's $F^\theta$ over $\mathbb{C}$), define $\Phi_{\mathcal{T}_4}(G) := \lim_{m \to \infty} \big(\inf_{T \text{ fits } G^{\boxtimes m}} \Phi(T)\big)^{1/m}$.
4. Because clique-fitting tensors are closed under $\oplus$ (disjoint union), $\otimes$ (strong product), and co-homomorphism pullback, $\alpha(C_7^{\boxtimes n}) \le \Phi_{\mathcal{T}_4}(C_7)^n$, giving $\Theta(C_7) \le \Phi_{\mathcal{T}_4}(C_7)$ for all $n$.
5. Passing the 16-check A3 Gauntlet ($C_5 = \sqrt{5}$, $G_{27} \le 7$, $W32.3$, $C_7 < \vartheta_7$) would separate $\Theta(C_7) < \vartheta(C_7)$ unconditionally.

---

## 2. Part (2a): Exact & High-Power Audit of $C_5^{\boxtimes m} \boxtimes G_{27}^{\boxtimes \ell}$

### 2.1 Spectral Equivalence & All-$(k,\ell)$ Classical Dual No-Gos (`proved (written proof, independently reviewed)`)

**Theorem 2.1 (Exact Spectral Equivalence for Opus Theorem A — `proved (written proof, independently reviewed)`).**
$$\tau := \min_{\substack{\Phi \in \Delta(\mathcal{G}) \\ \Phi(C_5) = \sqrt{5}}} \Phi(G_{27}) \;=\; \lim_{m \to \infty} \frac{\Theta(C_5^{\boxtimes m} \boxtimes G_{27})}{5^{m/2}} \;=\; \sup_{m,\ell \ge 1} \left(\frac{\alpha(C_5^{\boxtimes m} \boxtimes G_{27}^{\boxtimes \ell})}{5^{m/2}}\right)^{1/\ell} \;\in\; [\Theta(G_{27}),\, 9] \;\subseteq\; [6, 9].$$
*Proof:* By compactness of $\Delta(\mathcal{G})$ (`Zuiddam 2019`), $K := \{(\ln \Phi(C_5), \ln \Phi(G_{27})) : \Phi \in \Delta(\mathcal{G})\} \subset [\ln\sqrt{5}, \infty) \times [\ln 6, \infty)$ is compact and contains $(\ln\sqrt{5}, \ln 9)$ from $\vartheta$. Set $y_* := \ln \tau = \min\{y : (\ln\sqrt{5}, y) \in K\}$. For any $r = m/\ell > 0$, $\frac{1}{\ell}\ln(\Theta(C_5^{\boxtimes m} \boxtimes G_{27}^{\boxtimes \ell}) 5^{-m/2}) = \min_{(x,y) \in K}(r(x-\ln\sqrt{5}) + y) \le y_*$ is nondecreasing in $r$ (since $x \ge \ln\sqrt{5}$). Taking $m \to \infty$ at $\ell = 1$, minimizers $(x_m, y_m) \in K$ satisfy $0 \le x_m - \ln\sqrt{5} \le \frac{y_* - \ln 6}{m} \to 0$, so any cluster point $(x_\infty, y_\infty) \in K$ has $x_\infty = \ln\sqrt{5}$, forcing $\lim_{m\to\infty} f(m) = y_* = \ln \tau$. $\blacksquare$

**Theorem 2.2 (All-$(k,\ell)$ Classical Dual No-Gos — `proved (written proof, independently reviewed)`):**
1. **Minrank / Fractional Haemers (every field $\mathbb{F}$):** By Bukh–Cox multiplicativity of $\mathcal{H}_f^{\mathbb{F}}$ (proved self-contained in Round 2 via quotient subspace representations), $\operatorname{minrk}_{\mathbb{F}}(C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell}) \ge \mathcal{H}_f^{\mathbb{F}}(C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell}) = (25/4)^k \mathcal{H}_f^{\mathbb{F}}(G_{27})^\ell \ge (25/4)^k 6^\ell$. Already at $k=1$: $\operatorname{minrk}_{\mathbb{F}}(C_5^{\boxtimes 2}) \ge \lceil 25/4 \rceil = 7$ and $\operatorname{minrk}_{\mathbb{F}}(C_5^{\boxtimes 2} \boxtimes G_{27}) \ge \lceil 37.5 \rceil = 38 > 35$, diverging as $(5/4)^k$ relative to $5^k \cdot 7^\ell$.
2. **Lovász $\vartheta$, Schrijver $\vartheta'$, and Delsarte LP:** On $G_{27}$, $B_{G_{27}} := \frac{1}{27}(I + \frac{1}{2}A_{\overline{G_{27}}})$ is both PSD and entrywise nonnegative ($\in \mathrm{DNN}_{27}$) with $\langle J, B_{G_{27}} \rangle = 9$. Tensoring with $B_{C_5}^{\otimes 2k} \in \mathrm{DNN}$ gives $\vartheta'(C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell}) = \vartheta(C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell}) = 5^k \cdot 9^\ell > 5^k \cdot 7^\ell$.
3. **All Product Hermitian Inertia Bounds $M_1 \otimes M_2$:** If $M_2 \succeq 0$, $\operatorname{rk}(M_2) \ge \vartheta(G_{27}^{\boxtimes \ell}) = 9^\ell$ and $n_+(M_1) \ge 5^k \implies n_+ \ge 5^k 9^\ell$. If $n_-(M_2) \ge 1$, then using $n_+(M_2) \ge \alpha(G_{27}^{\boxtimes \ell}) \ge 6^\ell \ge 1$,
   $$n_+(M_1 \otimes M_2) = n_+(M_1)n_+(M_2) + n_-(M_1)n_-(M_2) \ge \min\!\big(n_+(M_2),\, n_-(M_2)\big)\operatorname{rk}(M_1) \ge \left(\frac{25}{4}\right)^k,$$
   which exceeds $5^k \cdot 7^\ell$ for all sufficiently large $k$ at every fixed $\ell \ge 1$. $\blacksquare$

### 2.2 Exact Product Certificates, Product-Inertia Bounds, and Symmetry-Reduction Audit

First, we establish an exact unimodular rank certificate for $G_{27}$ (`computer-assisted (exact arithmetic)`):
- $M_{G_{27}} := I_{27} - A_{G_{27}}$ has exact rational rank $7$ (`exact_fraction_rank = 7`), eigenvalues $(-9)^{(1)}, 0^{(20)}, (+6)^{(6)}$ (inertia $(6, 1)$), and contains the explicit $7 \times 7$ principal submatrix `[0, 1, 2, 3, 4, 5, 12]` (`a_0..a_5, c_{0,1}`) with **exact unimodular determinant $\det = -1$**, certifying $\operatorname{rank}_{\mathbb{F}}(I - A_{G_{27}}) = 7$ over **every** field $\mathbb{F}$ of any characteristic (including $\mathbb{F}_3$, answering Opus R2's mod-3 eigenvalue check).

Second, on $C_5$, let $\phi = \frac{1+\sqrt{5}}{2}$ and $M'_{C_5} := I_5 - \phi A_{C_5}$. Its eigenvalues are $(-\sqrt{5})^{(1)}, 0^{(2)}, (2+\phi)^{(2)}$ — exact inertia **$(n_+, n_-) = (2, 1)$** (`computer-assisted (exact arithmetic)`).

**Theorem 2.3 (Signed Inertia & Strip-Projection Bounds — `proved (written proof, independently reviewed)`):**
1. **All-$(m,\ell)$ inertia bound:** By Cauchy interlacing on $(M'_{C_5})^{\otimes m} \otimes (I_{27} - A_{G_{27}})^{\otimes \ell}$, whose positive inertia is $n_+(m,\ell) = \frac{3^m+1}{2}\cdot\frac{7^\ell+5^\ell}{2} + \frac{3^m-1}{2}\cdot\frac{7^\ell-5^\ell}{2}$,
   $$\alpha(C_5^{\boxtimes m} \boxtimes G_{27}^{\boxtimes \ell}) \;\le\; \frac{3^m \cdot 7^\ell + 5^\ell}{2}.$$
2. **All-$\ell$ closure at $m=1$:** $\alpha(C_5 \boxtimes G_{27}^{\boxtimes \ell}) \le \frac{3 \cdot 7^\ell + 5^\ell}{2} < \sqrt{5} \cdot 7^\ell$ for all $\ell \ge 1$. At $(m,\ell) = (1,1)$ this yields $\alpha(C_5 \boxtimes G_{27}) \le \mathbf{13}$ (1-line analytic certificate matching exact $\alpha = 13$).
3. **Strip projection (`C_5 \boxtimes H`):** Any $5 \times 2$ strip $C_5 \times \{j, j+1\} \times H$ in $C_5^{\boxtimes 2} \boxtimes H$ projects injectively onto an independent set of $C_5 \boxtimes H$, so summing over $j \in \mathbb{Z}_5$ gives $2|I| \le 5\,\alpha(C_5 \boxtimes H) \implies \alpha(C_5^{\boxtimes 2} \boxtimes H) \le \lfloor \frac{5}{2} \alpha(C_5 \boxtimes H) \rfloor$.
   - For $H = G_{27}$: $\alpha(C_5^{\boxtimes 2} \boxtimes G_{27}) \le \lfloor \frac{5 \cdot 13}{2} \rfloor = \mathbf{32} < 35$.
   - For $H = G_{27}^{\boxtimes 2}$: Theorem 2.3(1) gives $\alpha(C_5 \boxtimes G_{27}^{\boxtimes 2}) \le \frac{3 \cdot 49 + 25}{2} = \mathbf{86}$, hence $\alpha(C_5^{\boxtimes 2} \boxtimes G_{27}^{\boxtimes 2}) \le \lfloor \frac{5 \cdot 86}{2} \rfloor = \mathbf{215} < 245$ (sharpening the $K_4$-square + inertia bound $\lfloor 25 \cdot 37 / 4 \rfloor = 231$ by $16$).
4. **All-$\ell$ closure at $k=1$ ($m=2$):** $\alpha(C_5^{\boxtimes 2} \boxtimes G_{27}^{\boxtimes \ell}) < 5 \cdot 7^\ell$ holds for **all** $\ell \ge 1$ ($\ell=1$: $32<35$; $\ell \ge 2$: $K_4$-square + inertia gives $\frac{25}{8}(7^\ell + 5^\ell) < 5 \cdot 7^\ell$). More generally, $\frac{1}{2}(5/4)^k (1 + (5/7)^\ell) < 1$ closes $k=2$ for all $\ell \ge 4$ and $k=3$ for all $\ell \ge 12$, while failing for $k \ge 4$ ($\frac{1}{2}(5/4)^4 = 1.2207 > 1$). $\blacksquare$

#### Audited Finite Product Table (All Witnesses Verified at `0` Conflicts)

| Product Graph | $N$ | Witness | Exact / Proved UB | Opus Thm A Cap | Norm. $G_{27}$ Rate | Status & Epistemic Tag |
|---|---:|---:|---:|---:|---:|---|
| $C_5 \boxtimes G_{27}$ | `135` | **13** | **13** (exact) | `15.6525` | `5.8138` | **EXACT `13`** (`computer-assisted` + `proved`) |
| $C_5^{\boxtimes 2} \boxtimes G_{27}$ | `675` | **30** | **32** (strip UB) | `35` | `6.0000` | **CLOSED $< 35$:** `[30, 32]` (`proved` + witness) |
| $C_5^{\boxtimes 3} \boxtimes G_{27}$ | `3,375` | **65** | `80` (strip UB) | `78.2624` | `5.8138` | Witness `65` (`= 5 \cdot 13`), `0` conflicts |
| $C_5^{\boxtimes 2} \boxtimes G_{27}^{\boxtimes 2}$ | `18,225` | **180** | **215** (Thm 2.3) | `245` | `6.0000` ($\sqrt{180/5}$) | **CLOSED $< 245$:** `[180, 215]` (`proved` + witness) |
| $C_5^{\boxtimes 4} \boxtimes G_{27}$ | `16,875` | **150** | `200` (strip UB) | `175` | `6.0000` | Witness `150` (`= 25 \cdot 6`), `0` conflicts; `(2,1)` open |

#### Mandatory Symmetry-Reduction Audit (`computer-assisted (exact arithmetic)`)
1. **Vertex-transitivity of $C_5^{\boxtimes m} \boxtimes G_{27}$:** On `wick`, BFS generation from $S_6$, $a \leftrightarrow b$ swap, and an explicit double-six automorphism (`{0:0, 6:17}`) verified $|\mathrm{Aut}(G_{27})| = 51,840 = |W(E_6)|$ with $|\mathrm{Stab}_{W(E_6)}(0)| = 1,920$ acting transitively on the $16$ non-neighbors and $10$ neighbors of vertex $0$.
2. **Exact $\alpha(C_5 \boxtimes G_{27}) = 13$ (`OPTIMAL`):** Fixing $v_0 = 0$ is 100% lossless by vertex transitivity. Certified independently by three methods: (a) C++ Tomita branch-and-bound (`0.30s`, `500,304` nodes, `OPTIMAL 13`), (b) OR-Tools CP-SAT with $K_2 \boxtimes K_3$ maximal clique cuts (`0.33s`, `OPTIMAL 13`), and (c) the 1-line analytic Cauchy-interlacing upper bound `13` from Theorem 2.3(2).
3. **Partial symmetry-broken CP-SAT on $C_5^{\boxtimes 2} \boxtimes G_{27}$ (`675v`):** Fixing $v_0 = (0,0,a_0)$, the remaining $576$ non-neighbors decompose into **12 orbits** of $\mathrm{Stab}_{C_5^2}((0,0)) \times \mathrm{Stab}_{W(E_6)}(a_0)$ (order $8 \times 1,920 = 15,360$) of sizes `[4, 4, 8, 16, 40, 40, 64, 64, 64, 64, 80, 128]` (sum `576`). Partitioning into mutually exclusive orbit branches (`rep_k \in I`, avoiding orbits `0..k-1`) is provably lossless (`Ostrowski et al. 2011`) because every prior deleted orbit is $\mathrm{Stab}(0)$-invariant. CP-SAT proved orbits `7..11` (sizes `64..128`) **INFEASIBLE** for $\ge 31$, while the unconditional strip proof independently bounds the full graph at $\le 32 < 35$.

### 2.3 Combinatorial Anatomy & Open Refutation Windows (`(k, l)` Residual)
- **Why $\alpha(C_5 \boxtimes G_{27}) = 13$ is a parity gain (`5.8138 < 6`) and why uniform 3-sets cap at $30$:** In $G_{27}$, the compatibility graph $\mathcal{G}_3(G_{27})$ of independent 3-sets is a disjoint union of 6-cycles ($C_6$, bipartite!). Hence a 5-cycle of 3-sets cannot close on $C_5 \boxtimes G_{27}$ (max is $3+2+3+3+2=13$), and any uniform 3-set assignment on $U \subseteq V(C_5^{\boxtimes 2})$ forces $U$ bipartite ($|U| \le 10 \implies 3|U| \le 30$).
- **Remaining open windows to test Opus Theorem A:** $(k=2, \ell \in \{1,2,3\})$ (first target: $C_5^{\boxtimes 4} \boxtimes G_{27} \ge 176$ vs UB $200$), $(k=3, \ell \le 11)$, and $(k \ge 4, \forall \ell)$. For uniform homomorphisms $C_5^{\boxtimes 2k} \to \overline{G_{27}^{\boxtimes \ell}}$ (yielding $|I| = 25^k$), the smallest candidate window with $\frac{\ln 7}{\ln 5} < \frac{k}{\ell} < \frac{\ln 6}{\ln 4}$ is $(k,\ell) = (5,4)$, gated by the necessary Hadamard-Minrank condition $\operatorname{minrk}_{\mathbb{F}}(\overline{C_5^{\boxtimes 2k}}) \le 7^\ell$ (where $\operatorname{minrk}_{\mathbb{F}}(\overline{C_5^{\boxtimes 2}}) = 5$, $\mathcal{H}_f^{\mathbb{F}}(\overline{C_5^{\boxtimes 2}}) = 4.5$ proved in Round 2).

---

## 3. Part (2b): Non-Quantum 4-Tensors, `CR_{0,2}`, `Class U` Nullcone, and Krein $k=4$

### 3.1 Strict A3 Calibration Gauntlet & Fitting Soundness
- **Weak vs. Clique-Fitting (`proved`):** Requiring $T$ to vanish only on tuples whose value set is an independent set fails $\boxtimes$-submultiplicativity on $C_5^{\boxtimes 2}$ (`A=(0,0), B=(1,2), C=(2,4)` is independent while its projections `{0,1,2}`, `{0,2,4}` contain edges). Thus $\boxtimes$-soundness forces pairwise clique-fitting (`T_{iiii}=1`, $0$ on non-edges).
- **Track C Floor Redundancy:** For any $\boxtimes$-sound $\Phi$, $\Phi(C_7) \ge \Theta(C_7) \ge 3.258840066 > 3.21400115$; Track C's floor catches only unsound functionals.

### 3.2 Refuted Candidates & Exact Proof Summary (`proved (written proof, independently reviewed)`)

| Candidate Family | Killing Check(s) | Exact Proof & Verification Status |
|---|---|---|
| Single-copy $\operatorname{pr}_{\mathbb{F}}(T)$ & $\mathrm{CR}_{0,2}(T) \ge \operatorname{pr}_{\mathbb{F}}(T)$ | $C_5 = \sqrt{5}$, $C_7 < \vartheta_7$ | **Proved (all $\mathbb{F}$):** $\operatorname{pr}_{\mathbb{F}}(T) \ge 3$ on $C_5$ (`Neon Thm 1.1/2.3`, checked by Opus) and $\ge 4$ on $C_7$ (`Stage 40 Thm M2-4`). |
| $\widetilde{\mathrm{CR}}_{0,2}$ / `Ref(Q)` dominating any flattening $T_{A\|B}$ | $C_5 = \sqrt{5}$ ($\ge 2.5$), $C_7$ ($\ge 3.5$) | **Proved (all $\mathbb{F}$):** Diagonal-pair submatrix gives $\operatorname{rk}(T_{A\|B}) \ge \operatorname{minrk}_{\mathbb{F}}(G)$, asymptotically $\ge \mathcal{H}_f^{\mathbb{F}}(G)$ via Bukh–Cox multiplicativity (`Opus Thm K1`). |
| Merged-leg 3-tensor pullbacks | $C_5 = \sqrt{5}$ ($\ge 2.5$) | **Proved** (given Stage 38 `Thm W2-12(c)`): $T^{(34)}_{xyz}=T_{xyzz}$ fits $G$ as a 3-tensor and restricts $T'$. |
| SL-semistable 4-tensors over $\mathbb{C}$ and **every $\mathbb{F}_p$** | $C_5 = \sqrt{5}$ ($\ge 2.5$), $C_7$ ($\ge 3.5$) | **Proved (`Opus Thm K1'` + `Neon Algebraic K1'`):** Over $\mathbb{C}$ via Kempf–Ness; over **all $\mathbb{F}$** via Farkas' Lemma separating $u_{R_a}$ from $\Pi(\Phi)$, forcing $\zeta^\theta_{\mathbb{F}}(T) = \prod R_a^{\theta_a} \ge \operatorname{minrk}_{\mathbb{F}}(G)$. |
| Rank-$(3,3,3,3)$ concise $C_5$ clique-fitting 4-tensors | $C_5 = \sqrt{5}$ ($= 3$) | **Proved (all $\mathbb{F}$):** `Neon Thm 2.1` proves $\langle 3\rangle_4 \in \overline{\mathrm{SL}_3^4 \cdot T}$ unconditionally — **zero** nullcone tensors at $R=3$. |
| Symmetric circulant 4-tensors $T_{C_5}(a,b)$ | $C_5 = \sqrt{5}$ ($= 4$ or $5$) | **Proved (`Opus Thm U1`):** $D_5 \times S_4$ Hadamard-manifold barycenter reduction + 4 concurrent-line checks prove $T_{C_5}(a,b)$ is always SL-semistable ($F^\theta = \zeta^\theta = 5$, or $4$ at $P^*=(-1/2, 1/2)$ verified `rank=[4,4,4,4]`). |
| Clique 4-tensor $T_{\mathrm{clq}}^{(4)}$ & block-rank-1 tensors | $C_5 = \sqrt{5}$ ($\ge 3$), $C_7$ ($\ge 4$) | **Proved & verified over $\mathbb{Z}$ (all $\mathbb{F}$ incl. $\mathbb{F}_2$):** `a=(1,1,1,1), b=(1,0,0,0)` gives $\Delta = 1$, embedding $\langle 3\rangle_4 \le T_{\mathrm{clq}}^{(4)}(C_5)$ and $\langle 4\rangle_4 \le T_{\mathrm{clq}}^{(4)}(C_7)$ (`Opus Thm U2`). |
| Balanced $k=4$ $(+,+,-,-)$ Krein nuclear norms | $K_1=1$, $\overline{K_m}=m$, $G_{27}\le 7$ | **Proved & verified:** $\mathrm{O}(p,q)$-invariant null-cone collapse to $0$; cross-trace collapse to $|V|$; $\mathbb{R}^{m+2,2}$ isotropic shift $u_i = e_i + s n_1$ collapses $\overline{K_m} \to 1$ (`1.005` checked on $m=2,3,5$); $M=I-A_{G_{27}}$ gives $\|M\|_{S_1} = 45 \gg 7$; signature index $p_k - q_k = 5^k < 6^k$ unchanged by negating 2 legs; general-$J$ $\cosh$-blowup proved for all $n \ge 3$. |
| Char-$\neq 2$ affine pole-excluding 4-tensor functionals | $C_5, C_7, \sqcup$-additivity | **Proved (`Neon Thm 2.2` + `Opus K6`):** Numerator tensor $T_P$ (rescaled by $D(p_v^{\times 4})^{-1}$) eliminates denominators without lowering rank; Derksen $G$-stable rank over $\mathbb{F}_p$ ($p\neq 2$) asymptotically collapses to $\widetilde{\mathrm{sr}}_{\mathbb{F}_p}$; affine shifts/Cayley transforms break $\sqcup$ and $\boxtimes$. |

### 3.3 `Class U` Nullcone Non-Emptiness ($R \in \{4,5\}$) & Exact Surviving Open Residual

**Theorem 3.1 (`Class U` is Non-Empty at $m=1, R \in \{4, 5\}$ — `proved` + `computer-assisted`):**
Both families below are verified clique-fitting 4-tensors of $C_5$ lying in the concise $\mathrm{SL}_R^4$-nullcone via vertex-mixing 1-parameter subgroups (and both diverge under concise Sinkhorn scaling in `check_track2_strassen_g27.py`):
1. **Neon `T4, T5`:** Built from $P_{P_3}(x_4, x_0, x_1) = (x_4 - x_0)^3(x_4 - \frac{1}{2}x_0) + (x_1 - x_0)^3(x_1 - \frac{1}{2}x_0)$ plus $(x_2+x_3)^4$ (`T4`, $R=4$, 1-PS $(2,2,-5,1)$) or $x_2^4 + x_3^4$ (`T5`, $R=5$, 1-PS $(3,3,-8,1,1)$). Exact values $F^{(1/4)^4}(T_4) = 1 + 4(2/3)^{3/4} \approx 3.95115 < 4$ and $F^{(1/4)^4}(T_5) \approx 4.95115 < 5$.
2. **Opus `N1`:** $T = B \oplus e_2^{\otimes 4} \oplus e_3^{\otimes 4} \oplus e_4^{\otimes 4}$ ($R=5$), where $B = \frac{1}{4}W_4(e_0+e_1, e_0-e_1)$ with mode-0 $e_1$-sign flipped; verified exact 1-PS weight $+4 > 0$ on all nonzero basis entries under $(5, -11, 2, 2, 2)$.

**Why `T4, T5, N1` Do Not Beat $\sqrt{5}$ (`Opus Lemma E`, `proved`):**
For every $v \in \mathbb{Z}_5$, vertex $v+3$ is non-adjacent to both $v$ and $v+1$, so $T \ge T|_{\{v,v+1\}^4} \oplus \langle 1 \rangle$, forcing $F^\theta(T), \zeta^\theta(T) \ge 1 + \max_e F^\theta(T_e)$. Because `T4, T5, N1` split off direct summands on cliques, they satisfy $F^\theta \ge 3.951 > 3 > \sqrt{5}$.

**Exact Surviving Open Residual in Track 2 (`conjecture` / open):**
1. *(2a)* Whether $\sup_{k,\ell \ge 1} \alpha(C_5^{\boxtimes 2k} \boxtimes G_{27}^{\boxtimes \ell}) / (5^k 7^\ell) \le 1$ (equivalently $\exists\,\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5)=\sqrt{5}, \Phi(G_{27})\le 7$), first open at $(k,\ell) = (2,1)$ ($C_5^{\boxtimes 4} \boxtimes G_{27}$, witness `150` vs cap `175`, UB `200`).
2. *(2b)* Whether an *irreducible* (non-block-diagonal) nullcone / mismatched-rank (`(5,4,4,4)`) clique-fitting 4-tensor on $C_5^{\boxtimes m}$ ($m \ge 1, 2$) — where all 5 edge blocks $T_e$ sit in the 4-qubit nullcone with $F^\theta(T_e) < 1.5$ — can achieve $F^\theta(T)^{1/m} < 2.5$ (or $= \sqrt{5}$), or whether **every** point in $\Delta(\mathcal{T}_4)$ pulled back to graphs collapses to $\ge H_f$ (`2.5` on $C_5$, `3.5` on $C_7$) or $\ge \vartheta$.

---

## 4. Verification Artifacts
- Standalone verifier: [`checks/check_track2_strassen_g27.py`](../checks/check_track2_strassen_g27.py) (`python3 -B -W error`, single-threaded, zero `sympy`/`ortools`, `N <= 500` dense `float64` cap, `status: PASS`).
- Curated JSON certificate: [`data/track2_strassen_g27.json`](../data/track2_strassen_g27.json).
- Executive summary: [`runs/track2_summary.md`](../runs/track2_summary.md).
