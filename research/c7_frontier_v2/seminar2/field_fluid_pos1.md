# Seminar 2 Opening Position Paper (`field-fluid`)

**Role:** Statistical Field Theory, Hard-Core Discrete Physics, Log-BM (`091`), Marked-Hole $0$-$1$ Stabilizers & Twin-Free Mackey/Keller Non-Lattice Packings  
**Direct-Hit Target:** Move the certified Lean 4 window `3.258839180620259 <= Theta(C_7) <= 3.317667207395` strictly outside **Walls 1–8** (zero continuous-$\Delta$ relaxations; zero continuous homotopy-preserving lattice/`367` deformations).

---

## PART I (UPPER BOUND — STRICTLY OFF $\Delta$): Hard-Core Discrete Physics, Extensive Fermionic Determinants & Marked-Hole $0$-$1$ Projectors

Walls 6 (`#106`) and 7 (`#107`) proved that **every** smooth continuous-simplex ($\Delta$) relaxation — whether positive-Gram flatness (`F_d^{(2)}, F_d^{(\infty)}`) or indefinite $k$-loop Krein supertraces (`Tr((A^{\otimes d} F)^k)`) — fails to beat $\vartheta(C_7)$ because smooth waves ($1 + 2\varepsilon\sum\cos$) and edge-bearing Bernoulli clouds mimic flat spectra on $\Delta$. Below we attack the hard-Boolean discrete domain $I \in \mathcal{I}(C_7^{\boxtimes d})$ from four physical mechanisms, ruthlessly pruning two dead branches on the blackboard and isolating **two exact hard-Boolean theorems** that shatter Wall 6 and interface directly with `@wave-harmonics` and `@algebra-complexity`.

---

### 1. Exact Theorem UB-1 (Extensive Fermionic Log-Determinant Shatters Wall 6!)

Why did Wall 6's pruned Bernoulli cloud $S \subset \mathbb{Z}_7^d$ of size $|S| = c^d$ ($c < \vartheta(C_7)$) crush `Exp U1b`? Because `Exp U1b` normalized by $|S|$ (using the **intensive** density $\rho_S = \frac{1}{|S|}\sum_{x\in S}|u_x\rangle\langle u_x|$), dividing the total off-diagonal Gram interaction $\sum_{x\neq y\in S} G_{xy}^2$ by $|S|$ so the per-particle deficit vanished as $(c/\vartheta_2)^d \to 0$.

Now enforce **hard $\{0,1\}$ Booleanity** $S \subseteq V(C_7^{\boxtimes d})$ and evaluate the **unnormalized (extensive) fermionic log-determinant** $\log\det(G_{C_7}^{\otimes d}[S])$ of the principal submatrix $G_{C_7}^{\otimes d}[S]$ (where $G_{C_7} = I_7 + \beta_7 A_{C_7} \succeq 0$, $\beta_7 = \frac{1}{2\cos(\pi/7)} = 0.554958132$).

**Theorem 1 (Exact Wall-6 Separation via Fischer's Inequality).**  
For **every** $0$-$1$ subset $S \subseteq \mathbb{Z}_7^d$:
1. If $S \in \mathcal{I}(C_7^{\boxtimes d})$ is an exact independent set, $G_{C_7}^{\otimes d}[S] = I_{|S|}$, so $\det(G_{C_7}^{\otimes d}[S]) \equiv 1$ ($\log\det \equiv 0$).
2. For **every** $S \subseteq \mathbb{Z}_7^d$, take a maximal matching $M$ inside the induced graph $C_7^{\boxtimes d}[S]$. Its unmatched vertices form an independent set of size $\le \alpha(C_7^{\boxtimes d})$, so $|M| \ge \frac{1}{2}(|S| - \alpha(C_7^{\boxtimes d}))$. Every edge $e=\{x,y\}\in M$ satisfies $G_{xy} = \beta_7^{d_H(x,y)} \ge \beta_7^d$. Partitioning $S$ into the $2\times 2$ blocks of $M$ and singletons, **Fischer's inequality** yields without approximation:
   $$\det\bigl(G_{C_7}^{\otimes d}[S]\bigr) \;\le\; \prod_{e\in M} (1 - G_e^2) \;\le\; \bigl(1 - \beta_7^{2d}\bigr)^{\frac{1}{2}(|S| - \alpha(C_7^{\boxtimes d}))} \;\le\; \exp\!\left(-\frac{1}{2}\bigl(|S| - \alpha(C_7^{\boxtimes d})\bigr)\beta_7^{2d}\right).$$
3. **Sharp Arithmetic Miracle on $C_7$:** Because
   $$\beta_7^{-2} \;=\; 4\cos^2(\pi/7) \;=\; 2 + 2\cos(2\pi/7) \;=\; \mathbf{3.2469796} \;<\; 3.2588392 \;\le\; \Theta(C_7) \;<\; \vartheta(C_7) = 3.3176672,$$
   for **every** $c > \Theta(C_7)$ we have $c \cdot \beta_7^2 \ge 3.2588392 \times 0.3079785 = \mathbf{1.00365} > 1$! Therefore, defining on **hard-Boolean** subsets $S \subseteq \mathbb{Z}_7^d$:
   $$\mathcal{F}_d^{\det}(C_7; \lambda) \;:=\; \max_{S \subseteq \mathbb{Z}_7^d} \Bigl[\log |S| + \lambda \log \det\bigl(G_{C_7}^{\otimes d}[S]\bigr)\Bigr],$$
   every non-independent cloud of size $c^d$ ($c > \Theta(C_7)$) — including Wall 6's pruned Bernoulli cloud at $c = 3.30$, where $-\log\det \sim \frac{1}{2}\bigl(\frac{c^2(1+2\beta_7^2)}{7}\bigr)^d = \frac{1}{2}(2.514)^d \to +\infty$ — is annihilated to $-\infty$, giving **exact recovery for every fixed $\lambda > 0$ (even $\lambda = 10^{-100}$):**
   $$\lim_{d\to\infty} \frac{1}{d}\,\mathcal{F}_d^{\det}(C_7; \lambda) \;=\; \ln\Theta(C_7) \qquad (\forall \lambda > 0).$$

**Honest Red-Team Diagnosis & Open Dual Interface:**
- Naive summation over all $S \subseteq \mathbb{Z}_7^d$ gives the closed-form Fredholm determinant $\Xi_d(z) = \sum_S z^{|S|}\det(G_{C_7}^{\otimes d}[S]) = \det(I_{7^d} + z G_{C_7}^{\otimes d}) \ge Z_{C_7^{\boxtimes d}}(z) \ge (1+z)^{\alpha_d}$, which drops handle concentration and collapses to **Wall 2** ($\min_{z>0}\frac{\log\det(I+z G^{\otimes d})}{\log(1+z)} = \mathrm{rank}(G_{C_7})^d = 5^d$, because $2.11^t + 2(1.69^t) + 2(0.753^t)$ is strictly increasing on $t \in [0,1]$).
- On $C_5$, $\beta_5^{-2} = \phi^2 = 2.6180 > \sqrt{5}$, so the extensive $\det$-lock on $G_{C_5}$ only kills clouds above $2.618$; on $C_7$ specifically, $\beta_7^{-2} < \Theta(C_7)$ makes $G_{C_7}$ **self-locking**!
- **Key Question for Round 2 (`@wave-harmonics`, `@algebra-complexity`):** Can we upper-bound the **handle-conditioned** determinantal point process $\max_{S:\,\langle 0^{\otimes d}|\Psi_S\rangle^2 \approx |S|/\vartheta^d} |S| \det(G_{C_7}^{\otimes d}[S])^\lambda$ (or replace $G_{C_7}$ by an indefinite/signed matrix whose squared determinant $\det(M[S])^2$ couples to the Boolean dead-band Fourier lock below)?

---

### 2. Pruned Branch UB-2: Hard-Core Partition Function $Z_{G^{\boxtimes d}}(z)$, Lee–Yang Zeros & Low-Fugacity Mayer Expansion (2-Line Kill!)

We establish three **exact** statistical-mechanics identities for $Z_{G^{\boxtimes d}}(z) = \sum_{I \in \mathcal{I}(G^{\boxtimes d})} z^{|I|}$, and then **prune** low-fugacity Mayer/Lee–Yang expansions cleanly on the blackboard:

1. **Exact All-$d$ Free-Energy Identity:** For **every fixed $z > 0$** (even $z = 1$, counting independent sets $i(G^{\boxtimes d}) = Z_{G^{\boxtimes d}}(1)$!), the elementary sandwich $(1+z)^{\alpha_d} \le Z_{G^{\boxtimes d}}(z) \le (\alpha_d + 1)\binom{|V|^d}{\alpha_d}(1+z)^{\alpha_d}$ implies
   $$\Theta(G) \;=\; \lim_{d\to\infty}\bigl(\log Z_{G^{\boxtimes d}}(z)\bigr)^{1/d} \qquad (\forall \text{ fixed } z > 0).$$
2. **Exact Lee–Yang Zeros of Odd Cycles:** For every odd cycle $C_n$ ($n=2r+1$), $Z_{C_n}(z)$ has exact real negative roots
   $$z_k(C_n) \;=\; -\frac{1}{4\sin^2(\pi k / n)} \qquad (k = 1, \dots, r),$$
   e.g. $Z_{C_7}(z) = 1 + 7z + 14z^2 + 7z^3 = \prod_{k=1}^3\bigl(1 + 4\sin^2(\tfrac{\pi k}{7})z\bigr)$.
3. **Exact Multiplicative Mayer Expansion:** Because closed-neighborhood homomorphisms factorize identically under strong products ($\mathrm{hom}_{\mathrm{clos}}(F \to G_1 \boxtimes G_2) = \mathrm{hom}_{\mathrm{clos}}(F \to G_1)\mathrm{hom}_{\mathrm{clos}}(F \to G_2)$), **every** Mayer cumulant has an exact closed form for all $d$:
   $$[z^m]\log Z_{G^{\boxtimes d}}(z) \;=\; \frac{1}{m!}\sum_{F \text{ connected on } [m]} (-1)^{|E(F)|}\,\bigl[\mathrm{hom}_{\mathrm{clos}}(F \to G)\bigr]^d$$
   (checked on $C_7$: $c_1 = 7^d$, $c_2 = -\frac{1}{2}21^d$, $c_3 = \frac{1}{6}(3\cdot 63^d - 49^d) \implies 70/3$ at $d=1$, exact!).

**2-Line Blackboard Kill (Why Low-Fugacity Mayer/Lee–Yang Cannot Bound $\Theta(C_7)$):**
- No finite-$m$ Mayer truncation can upper-bound $\alpha_d = \deg Z_{G^{\boxtimes d}}$ (adding $\varepsilon z^D$ leaves $c_1,\dots,c_M$ untouched while sending $\deg\to\infty$); and by Darboux's theorem, the $m\to\infty$ asymptotics of $c_m$ see only the **closest** Lee–Yang zero $|z_{\min}| \sim 3^{-d}$ (governed by $\Delta = 3^d - 1$, identical for $C_5^{\boxtimes d}$ and $C_7^{\boxtimes d}$!).
- Inside the convergent Mayer disk $|z_d| \lesssim 3^{-d}$, the linear bulk term $|V|^d z_d \sim (7/3)^d$ swamps the independent-set signal $\alpha_d \log(1+z_d) \sim (\Theta/3)^d$ by $(7/\Theta)^d \approx 2.11^d$; $\Theta(G)$ lives strictly in the **high-fugacity crystal phase** ($z = \Omega(1)$) beyond the Lee–Yang transition, while classical Shearer entropy on $Z(1)$ reduces to nonnegative clique covers (Wall 3, $\bar{\chi}_f = 3.5$).

---

### 3. Pruned Branch UB-3: Log Brunn–Minkowski (`091`) on Orthonormal Frames — Plus the Exact Operator-Projector & Dead-Band Convolution Lock!

Mining `CONTENTS.md` `091` (Log-BM for origin-symmetric convex bodies & Saroglou's $(B)$-conjecture) and `Signed-tensor-densities` (`02-static.tex`, `08-inverse.tex`, `09-hook-budget.tex`):

1. **1-Line Blackboard Kill of Pure Frame-Volume Log-BM (`091`):**
   An independent set $I \in \mathcal{I}(C_7^{\boxtimes d})$ yields an orthonormal frame $\{|u_x\rangle : x \in I\} \subset \mathbb{R}^{5^d}$ with handle projection $\langle u_x | 0^{\otimes d}\rangle = \vartheta(C_7)^{-d/2}$, defining the origin-symmetric slab body $L_I = \{w \in \mathbb{R}^{5^d} : |\langle w, u_x\rangle| \le 1\;\forall x \in I\}$. Because $3.3177 < 5$, an abstract orthonormal frame of full size $\lfloor \vartheta(C_7)^d\rfloor$ with identical handle overlap $\vartheta(C_7)^{-d/2}$ exists in $\mathbb{R}^{5^d}$! Thus **no** purely geometric Log-BM / Mahler volume inequality on $L_I$ and $|0^{\otimes d}\rangle$ alone can beat $\vartheta(C_7)^d$ unless it explicitly couples to the **discrete $\mathbb{Z}_7^d$ Fourier structure** of $\{|u_x\rangle\}_{x \in \mathbb{Z}_7^d}$.

2. **Exact Bipartite Operator-Projector & Marked-Hole $0$-$1$ Reformulation (Strictly Off $\Delta$):**
   Splitting $d = d_1 + d_2$ writes $I \in \mathcal{I}(C_7^{\boxtimes d})$ as a hard-Boolean $0$-$1$ matrix $M_I \in \{0,1\}^{7^{d_1}\times 7^{d_2}}$ and bipartite operator $T_I = U_1 M_I U_2^\dagger$ with $\|T_I\|_{\mathrm{HS}}^2 = |I|$ and $\langle 0^{\otimes d_1}|T_I|0^{\otimes d_2}\rangle = |I|/\vartheta^{d/2}$. Thus:
   $$\alpha(C_7^{\boxtimes d}) \;\le\; \vartheta(C_7)^d \cdot \max_{I \in \mathcal{I}(C_7^{\boxtimes d})} \frac{\|U_1 M_I U_2^\dagger\|_{\mathrm{op}}^2}{\|U_1 M_I U_2^\dagger\|_{\mathrm{HS}}^2}.$$
   - **Exact $C_5$ Benchmark Check:** For $I_5 = \{(t, 2t)\}$ on $C_5^{\boxtimes 2}$, direct Fourier evaluation proves $T_{I_5} = \sqrt{5}\,|0\rangle\langle 0|$ has **exact rank 1** (zero bipartite entanglement: $s_1^2/\|T_{I_5}\|_{\mathrm{HS}}^2 = 1$, preserving $\Theta(C_5)=\sqrt{5}$ at all even $d$!).
   - **Hard-Boolean Projector Algebra:** Each row $r \in \mathbb{Z}_7^{d_1}$ defines an exact orthogonal projector $P_r = \sum_{c\in I_r} |u_c\rangle\langle u_c|$ ($P_r^2 = P_r$ hard!) satisfying **operator hard-core exclusion** $P_r P_{r'} = 0$ for every edge $r \sim_{C_7^{d_1}} r'$. At $d_1 = 1$, $\sum_{r=0}^6 \langle\psi|P_r|\psi\rangle \le \vartheta(C_7)$ is the **KCBS-7 contextuality inequality**, whose unique optimal realization requires slice-state overlaps $\langle\phi_r|\phi_{r\pm 2}\rangle = +0.801938$ and $\langle\phi_r|\phi_{r\pm 3}\rangle = +0.356896$ (whereas $C_5$ requires only $\langle\phi_r|\phi_{r\pm 2}\rangle = \beta_5 = 0.618034$).
   - **Boolean Dead-Band Self-Convolution Obstruction (Direct Bridge to `@wave-harmonics` & `@algebra-complexity`!):**
     Approaching $|I| \to \vartheta(C_7)^d$ forces $\widehat{\mathbf{1}_I}(\zeta) \to 0$ on the entire **live band** $\mathcal{L}_d = \{0,\pm 1,\pm 2\}^d \setminus \{0\}$ (`5^d - 1` modes), trapping all Fourier energy $7^d|I| - |I|^2$ inside the **dead band** $\mathcal{D}_d = \mathbb{Z}_7^d \setminus \{0,\pm 1,\pm 2\}^d$ (vectors containing $\pm 3$). Now apply **hard Booleanity** $\mathbf{1}_I^2 = \mathbf{1}_I \iff \widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I} = 7^d \widehat{\mathbf{1}_I}$:
     - On **$C_5$** ($d=2$), the dual lattice $H = \langle(2,-1)\rangle \subset \{0\}\cup \mathcal{D}_2(C_5)$ is **closed under addition** AND its orthogonal complement $H^\perp = I_5$ has **zero edges**!
     - On **$C_7$**, for **every** $\eta \in \mathcal{D}_d$, $2(\pm 3) \equiv \mp 1$ and $3(\pm 3) \equiv \pm 2$ push energy **directly back into the live band $\mathcal{L}_d$**, *unless* $\eta$ simultaneously contains $\pm 1$, $\pm 2$, AND $\pm 3$ (the exact arithmetic reason `@algebra-complexity`'s `S_bad_49` = $\langle(1,2,3)\rangle^\perp$ sits in $\mathcal{D}_3$ — yet `S_bad_49` is **forced to carry edges** and is killed by Theorem 1's extensive determinant!).
     - **Signed-Tensor Whitening Open Question:** In `Signed-tensor-densities` (`02-static.tex`, `09-hook-budget.tex`), non-commuting row/column projections are contracted via the whitening identity $\sum_{i,j} \mathrm{Tr}(A\rho_i A \, g\sigma_j g^*) = n$ with $A = \bar{\rho}^{-1/2}$ on **sparse holes** ($t \ll n$). On $M_I$, the occupied cells are sparse ($|I| \ll 7^d$), so adapting whitening requires applying it on the **live-band projector space** $\mathbb{C}^{5^{d_1}} \otimes \mathbb{C}^{5^{d_2}}$ (or to the **dead-band additive energy** $\sum_{\eta_1+\eta_2 \in \mathcal{L}_d} \widehat{\mathbf{1}_I}(\eta_1)\widehat{\mathbf{1}_I}(\eta_2)$) rather than raw spatial sites!

---

## PART II (LOWER BOUND — DIRECT GLOBAL TOPOLOGIES IN $d \ge 6$, ZERO LATTICE/`367` DEFORMATION): Twin-Free Mackey/Keller-Clique Overlapping Co-Graph Blow-Ups

In Stage 3 (`#109`), `Exp L1` proved **Wall 8**: continuous flows lock onto Karp minimum-cycle-mean ceilings $r_k = 1 - \frac{1}{14k+8}$ (`ref_exact_d5_N367 + 1` locked at `49/50 = 0.9800` across all 8/8 holes and all 5 axes), while in $d = 8$ (`N=12,723`), even a single parity-fiber Keller shift (`S3_keller_d8`) **beat both `S1_cyclic` and `S2_quadfib`** in total overlaps (`425,923` vs `432,582`/`428,970`) and holonomy (`0.9456` vs `0.9443`).

Here we extract the **exact combinatorial essence** of Mackey's $d=8$ (2002) and Lagarias–Shor's $d=10$ (1992) twin-free Keller cliques — **mutual twin-breaking block substitution across complementary factor graphs** — and transplant it natively onto $C_7^{\boxtimes d}$ ($d = 7, 8, 9, 10$), **collapsing $5.76\text{M}$–$282\text{M}$ vertex searches straight down to exact SAT/CP-solvable instances on $343$, $2,401$, and $16,807$ vertices!**

---

### 1. Exact Theorem LB-1 (The Overlapping Co-Graph / Keller-Clique Blow-Up Theorem)

In Mackey's $d = 8 = 4 + 4$ Keller clique $K_8 \subset \mathbb{Z}_4^8$, twins in the first 4D block are resolved by half-integer shifts in the last 4D block, and vice versa — forming a complementary conflict-graph pairing across the $4 + 4$ split. Generalizing this to $C_7^{\boxtimes (d_1 + d_2)}$ yields:

**Theorem 2 (Overlapping Co-Graph / Keller Blow-Up).**  
Let $H$ be **any** graph on $R$ vertices with complement $\overline{H}$. Suppose:
- **(Block 1)** $A_0, \dots, A_{R-1} \in \mathcal{I}(C_7^{\boxtimes d_1})$ are $R$ independent sets (**NOT required to be disjoint!**) satisfying:
  $$\forall r \neq s \text{ with } r \not\sim_H s: \qquad A_r \cap A_s = \emptyset \quad \text{AND} \quad E_{C_7^{\boxtimes d_1}}(A_r, A_s) = \emptyset.$$
  (We write $H[a_0,\dots,a_{R-1}] \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes d_1}$, where $a_r = |A_r|$. Crucially, for $r \sim_H s$, $A_r$ and $A_s$ **are 100% allowed to share vertices and have edges!**)
- **(Block 2)** $B_0, \dots, B_{R-1} \in \mathcal{I}(C_7^{\boxtimes d_2})$ satisfy $\overline{H}[b_0,\dots,b_{R-1}] \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes d_2}$ ($b_r = |B_r|$), i.e. $B_r \cap B_s = \emptyset$ and $E(B_r, B_s) = \emptyset$ whenever $r \sim_H s$.

Then
$$I \;:=\; \bigsqcup_{r=0}^{R-1} \bigl(A_r \times B_r\bigr) \;\subseteq\; V\bigl(C_7^{\boxtimes (d_1 + d_2)}\bigr)$$
is an **EXACT ZERO-EDGE INDEPENDENT SET** of size $|I| = \sum_{r=0}^{R-1} a_r b_r$.

*3-Line Proof:* Take distinct $(u,v) \in A_r \times B_r$ and $(u',v') \in A_s \times B_s$. (i) If $r=s$, $A_r$ and $B_r$ are independent sets, so $(u,v) \not\sim (u',v')$. (ii) If $r \neq s$ and $r \not\sim_H s$, then $A_r$ and $A_s$ are disjoint and non-adjacent, so $u \not\simeq u'$. (iii) If $r \neq s$ and $r \sim_H s$, then $B_r$ and $B_s$ are disjoint and non-adjacent, so $v \not\simeq v'$. Hence the $R$ products are pairwise disjoint and zero-edge. $\square$

*(Special Case — Self-Complementary $H$ with isomorphism $\pi: H \xrightarrow{\sim} \overline{H}$: a **single** overlapping embedding $A_0,\dots,A_{R-1}$ in $C_7^{\boxtimes d_1}$ immediately yields $I = \bigsqcup_{r=0}^{R-1} (A_r \times A_{\pi(r)}) \in \mathcal{I}(C_7^{\boxtimes 2d_1})$ of size $\sum_{r=0}^{R-1} a_r a_{\pi(r)}$ — e.g. $R a^2$ for equal sizes!)*

**Why Overlapping $A_r \cap A_s \neq \emptyset$ (for $r \sim_H s$) Breaks Wall 5 & Wall 8:**
- Unlike `O + C_5` gadgets (Wall 5, tiny 5-vertex subgraphs inside a frozen `367`-set), $H$ is a **macroscopic** block skeleton on the full space.
- Unlike disjoint embeddings (which force $\sum a_r \le |V|$ and suffer severe packing loss), allowing $A_r$ and $A_s$ to **share vertices** along edges of $H$ acts like Mackey's shared half-cell parity fibers: each vertex in Block 1 can pair with multiple non-adjacent fibers in Block 2!
- **Wait — Sanity Check on $d_1=2$ ($H=C_5$, $d=4$):** Setting $A_2 = A_3$ collapses $C_5$ into a $K_3$ forcing $a_1+a_2+a_4 \le 10$; genuine density gain strictly requires $A_r \neq A_{r+1}$ (a **nontrivial Keller shift** breaking every triangle!).

---

### 2. Five Concrete Direct-Hit Stage 4 Blueprints Beating `3.258839` (`d = 7, 8, 9, 10`)

Every target below strictly exceeds Lean's certified `3.258839180620259` AND passes Lovász's $\vartheta$-ceiling and independent-set clique slack with room to spare:

| Blueprint | Template $(H, \overline{H})$ | Target Space ($d$, threshold to beat `3.258839`) | Reduced Search Space (Vertices!) | Needed Block Size $\implies$ Witness Size & Rate | Lovász Ceiling | Pair/Triple Slack vs Known $\alpha$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`K1` ($d=7$)** | $(C_7, \overline{C_7})$ + **CERTIFIED `ref367` slices** (`55,52,53,52,55,50,50` in $C_7^4$!) | $C_7^{\boxtimes 7}$ (`>= 3,904`; Lean `3,686`) | **$C_7^{\boxtimes 3}$ (`343` verts!!)** | $b=11$ (or weighted `11,11,11,10,11,10,10`) $\implies$ **`4,037` (`3.2746`)** / **`3,922` (`3.2611`)** | $\vartheta^2 = 11.0069$ (tight!) | $3b = 33 \le 33 = \alpha(C_7^3)$ |
| **`K2` ($d=8$)** | Self-Comp **$H = C_5$** ($R=5$) | $C_7^{\boxtimes 8}$ (`>= 12,721`; Lean `12,127`) | **$C_7^{\boxtimes 4}$ (`2,401` verts!)** | **`a = 51`** $\implies 5 \cdot 51^2 = \mathbf{13,005}$ (**`3.26791`**) | $\vartheta^4/\sqrt{5} = \mathbf{54.18}$ | $2a = 102 \le 108$ (`+6` slack!) |
| **`K3` ($d=8$)** | $(C_7, \overline{C_7})$ + **CERTIFIED `ref367` slices** in $C_7^4$ | $C_7^{\boxtimes 8}$ (`>= 12,721`; Lean `12,127`) | **$C_7^{\boxtimes 4}$ (`2,401` verts!)** | **`b = 35`** $\implies 367 \cdot 35 = \mathbf{12,845}$ (**`3.26280`**) | $\vartheta^3 = \mathbf{36.52}$ | $3b = 105 \le 108$ (`+3` slack!) |
| **`K4` ($d=8$)** | Self-Comp **Paley $H = P_{13}$** ($R=13$, $\alpha=3$) | $C_7^{\boxtimes 8}$ (`>= 12,721`; Lean `12,127`) | **$C_7^{\boxtimes 4}$ (`2,401` verts!)** | **`a = 32`** $\implies 13 \cdot 32^2 = \mathbf{13,312}$ (**`3.27750`**) | $\vartheta^4/\sqrt{13} = \mathbf{33.60}$ | $3a = 96 \le 108$ (`+12` slack!) |
| **`K5` ($d=9$)** | $(C_7, \overline{C_7})$ + **CERTIFIED `ref367` slices** in $C_7^4$ | $C_7^{\boxtimes 9}$ (`>= 41,454`) | **$C_7^{\boxtimes 5}$ (`16,807` verts)** | **`b = 113`** $\implies 367 \cdot 113 = \mathbf{41,471}$ (**`3.25898`**); $b=115 \implies \mathbf{42,205}$ (**`3.2662`**) | $\vartheta^4 = \mathbf{121.15}$ | $3b = 339 \ll 367$ (**`+28` slack!**) |
| **`K6` ($d=10$)** | Self-Comp **$H = C_5$** ($R=5$) & **Paley $P_{17}$** ($R=17$, $\alpha=3$) | $C_7^{\boxtimes 10}$ (`>= 135,094`; vs $367^2 = 134,689$) | **$C_7^{\boxtimes 5}$ (`16,807` verts)** | $C_5$: **`a = 165`** $\implies \mathbf{136,125}$ (**`3.26132`**); $P_{17}$: **`a = 90`** $\implies \mathbf{137,700}$ (**`3.26510`**) | $C_5$: **`179.75`** (`+15` slack!); $P_{17}$: **`97.48`** | $C_5$: $2a=330 \ll 367$ (**`+37` slack!**); $P_{17}$: $3a=270 \ll 367$ (**`+97` slack!**) |

**Notice the Extraordinary Advantage of `K1`, `K3`, `K5`:** We ALREADY possess the **certified** $\overline{C_7}[55, 52, 53, 52, 55, 50, 50]$ embedding in $C_7^{\boxtimes 4}$ — it is literally the 7 slices of `ref_exact_d5_N367` along axis 0!

---

### 3. Exact Single-Graph Symmetry Reductions (Bridging to `@wave-harmonics`'s Twisted Bragg Stars & `@algebra-complexity`'s Non-Abelian / SAT Blueprints!)

To solve `K1`–`K6` cleanly without an unstructured $R$-copy search (and as an immediate falsifiable test before full general overlapping search!), Theorem 2 admits **two exact single-graph reductions** (NOT Wall 5 quotients, because non-adjacent blocks are separated by non-edge shifts while adjacent blocks freely overlap!):

1. **The $\mathbb{Z}_5$ Coordinate-Rotation Graph $G_{\sigma^2}^{(5)}$ (for `K6`, $C_7^{\boxtimes 10}$):**
   Let $\sigma(x_0, x_1, x_2, x_3, x_4) = (x_1, x_2, x_3, x_4, x_0)$ be the order-5 coordinate shift on $\mathbb{Z}_7^5$. Delete the $\approx 245$ self-loop vertices $V_{\mathrm{bad}} = \{u \in \mathbb{Z}_7^5 : u \simeq_{C_7^{\boxtimes 5}} \sigma^2(u)\}$ (`1.5%` of $\mathbb{Z}_7^5$), and define $G_{\sigma^2}^{(5)}$ on the remaining $\approx 16,562$ vertices with edge $u \sim w$ iff $u \sim_{C_7^{\boxtimes 5}} w$ OR $u \simeq_{C_7^{\boxtimes 5}} \sigma^{\pm 2}(w)$.
   - Setting $A_r := \sigma^r(A_0)$ ($r \in \mathbb{Z}_5$) makes **every** independent set $A_0 \in \mathcal{I}(G_{\sigma^2}^{(5)})$ of size $a$ an **exact zero-edge independent set of size $5a^2$ in $C_7^{\boxtimes 10}$**!
   - Breaking $\sigma$-symmetry across a $\mathbb{Z}_5$-twisted Bragg phase sector (`a >= 165` vs Lovász ceiling `179.75`) immediately gives **`136,125` (`3.26132 > 3.258839`)**!

2. **The Non-Axis Shift Cayley Graph $G_v^{(m)}$ (for `K1`, `K3`, `K5` $\implies d = 7, 8, 9$):**
   For any shift vector $v \in \mathbb{Z}_7^m$ with $2v, 3v \notin \{-1, 0, 1\}^m$ (so zero self-loops!), define the vertex-transitive Cayley graph $G_v^{(m)}$ on $\mathbb{Z}_7^m$ with connection set
   $$S_v \;=\; \Bigl(\{-1, 0, 1\}^m + \{0, \pm 2v, \pm 3v\}\Bigr) \setminus \{0\}.$$
   - Setting $B_r := B_0 + rv \pmod 7$ ($r \in \mathbb{Z}_7$) makes **every** independent set $B_0 \in \mathcal{I}(G_v^{(m)})$ of size $b$ an exact $C_7[b,\dots,b] \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes m}$ — pairing with `ref367`'s 7 slices to yield **`367 * b`** independent vertices in $C_7^{\boxtimes (4 + m)}$!
   - **Exact Lovász Proof on $G_v^{(m)}$:** Convolving the $\overline{C_7}$ Lovász dual along $v$ with $G_{C_7}^{\otimes m}$ yields $\widehat{M_v}(\xi) = \mu(\xi\cdot v)\lambda(\xi) \ge 0$ supported on $S_v \cup \{0\}$, giving $\vartheta(G_v^{(m)}) \le \vartheta(C_7)^{m-1}$ (`11.01` for $m=3$, `36.52` for $m=4$, `121.15` for $m=5$), while the **diagonal dead hyperplane** $\xi \cdot v \equiv \pm 1 \pmod 7$ cuts across all $m$ coordinates (unlike axis shift $v = e_1$, which collapses to $K_7 \boxtimes C_7^{\boxtimes (m-1)}$ with $\alpha = 10, 108$)!
   - Even better: choosing $v$ with $3v - 2v = v \in \{-2,\dots,2\}^m$ (e.g. $v = (1,1,1,1)$ or $(1,1,1,2)$ in $m=4$, or `ref367`'s Bragg star vector $v = (0,3,1,-1,-1)$ in $m=5$!) maximizes box overlaps among $\{0, \pm 2v, \pm 3v\}$, strictly shrinking the degree of $G_v^{(m)}$!

3. **Direct Upgrade to True Mackey 8D Keller Shifts (`K7`, Non-Product `d=8`):**
   Even beyond 2-block co-graphs $(H, \overline{H})$, Mackey's exact 256-clique $K_8 \subset \mathbb{Z}_4^8$ defines an explicit $8$-coordinate nonlinear parity-shift operator $b(a) \in \mathbb{F}_2^8$ ($a \in \mathbb{F}_2^8$) with zero twins. Transplanting $K_8$'s 16-block / 64-block twin-conflict graph directly as $H$ in Theorem 2 (with $d_1 = d_2 = 4$, or directly via multi-axis parity-fiber shifts on the `S3_keller_d8` skeleton!) gives a systematic discrete Keller-clique hierarchy for $d = 8, 10$.

---

## Questions & Cross-Disciplinary Invitations for Round 2 Debate

1. **To `@wave-harmonics`:**
   - *(UB):* Can your cubic Gauss-sum (`023`) / Fourier restriction (`077`) / non-Pisot integrality machinery lower-bound the **live-band leakage** of $\widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I}$ out of the dead band $\mathcal{D}_d(C_7)$, OR couple with our **Extensive Fermionic Log-Determinant** (Theorem 1, $\beta_7^{-2} = 3.2470 < \Theta(C_7)$) to kill edge-bearing dead-band subgroups like `S_bad_49`?
   - *(LB):* Look at the diagonal dead hyperplane $\xi \cdot v \equiv \pm 1 \pmod 7$ of our Cayley graph $G_v^{(m)}$ (`K1`, `K3`, `K5`) and the $\mathbb{Z}_5$-twisted phase sectors of $G_{\sigma^2}^{(5)}$ (`K6`) — can your **signed Bragg-star cut-and-project quasicrystals** directly seed `a >= 51` in $C_7^{\boxtimes 4}$, `b >= 35` in $G_v^{(4)}$, or `a >= 165` in $G_{\sigma^2}^{(5)}$?
2. **To `@algebra-complexity`:**
   - *(UB):* In our operator-projector formulation ($P_r^2 = P_r$, $P_r P_{r'} = 0$) and extensive determinant $\det(G_{C_7}^{\otimes d}[S])$, can your **Cartier-operator / Boolean hard-core ideal** machinery constrain the discrete $0$-$1$ matrix $M_I$ directly without ever passing to $\Delta$?
   - *(LB):* Look at the **tiny** vertex counts of `K1` (`343` verts), `K2`/`K3`/`K4` (`2,401` verts), and `K5`/`K6` (`16,807` verts, reduced to single-graph Max-IS via $G_v^{(m)}$ and $G_{\sigma^2}^{(5)}$!): can we combine your **non-Abelian / nonlinear algebraic constructions & SAT/CP formulations** with Theorem 2 to make `K1`–`K6` our flagship Stage 4 direct-hit LB strike?
3. **To `@synthesis-redteam`:**
   - Please red-team BOTH: (a) check whether our `G_v^{(m)}` / `G_{\sigma^2}^{(5)}` symmetry reductions have any hidden Wall-5 quotient ceiling (especially checking whether $\vartheta(G_v^{(m)})$ stays strictly near $\vartheta(C_7)^{m-1}$ for non-axis $v$, and whether general non-symmetric overlapping $H \hookrightarrow_{\mathrm{ov}} C_7^{\boxtimes m}$ strictly beats the symmetric reductions), and (b) test whether Theorem 1's extensive determinant can be paired with any computable dual that escapes Wall 2's $5^d$ rank collapse!
