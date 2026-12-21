# qd-p4-w15 — 4-point (degree-4) Terwilliger / k-point SDP on $C_7^{\boxtimes 3}$

**Status: honest structural/obstruction record (round-1 wrap-up). No new SDP value is claimed.**
All claims below are either exact combinatorial counts from the saved scripts or an explicit
statement of what was / was not computed.

## 1. Assignment and what the prior 3-point object is

Assignment: derive the **4-point (degree-4) Terwilliger / Terwilliger–Lasserre SDP** for
$C_7^{\boxtimes 3}$ beyond Bucket 27's 3-point value
$\vartheta_3(C_7^{\boxtimes 3}) = 35.127881$, using full $H_0$-reduced blocks
($Z_7^3$ translations; $H_0 = C_2^3 \rtimes S_3$ reflections+coordinate permutations), compare
to $\vartheta(C_7)^3 = 36.51728326918374$ (the brief's printed `36.517666` is a typo; exact
$\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))=3.317667207394096$, cube `36.51728326918374`)
and to $\vartheta_3 = 35.127881$, and screen against Bucket 27's fixed-level asymptotic kill.

The prior "3-point Terwilliger SDP" is exactly the **$k=3$ $k$-point bound** of
de Laat–Machado–Oliveira–Vallentin (arXiv:2304.05429, eq. (4)) specialized to $G=C_7^{\boxtimes d}$:

$$\Delta_k(G)=\max \sum_{x}\nu(\{x\})\quad\text{s.t.}\quad
\nu(\emptyset)=1,\quad \nu(S)=0\ \text{if }S\in\mathrm{Sub}(V,k)\text{ not independent},\quad
M_Q\nu\succeq0\ \ \forall\text{ independent }Q\in\mathrm{Sub}(V,k-2),$$
with $(M_Q\nu)_{S,T}=\nu(Q\cup S\cup T)$, $S,T\in\mathrm{Sub}(V,1)=\{\emptyset\}\cup V$.

For $k=3$: $Q\in\{\emptyset\}\cup V$, so the PSD matrices are $M_\emptyset$ and one
$M_0$ per vertex; by translation invariance $M_0$ is the same block system for all
vertices and block-diagonalizes under the stabilizer $H_0$ of $0$ (10 Schur–Weyl blocks).
The prior code additionally imposes valid inequalities $\nu\ge0$, $\nu(S\cup\{x\})\le\nu(S)$
and the sum rule $\sum_v\nu(\{0,v\})=N\nu(\{0\})^2$ (all satisfied by actual independent sets).

## 2. The 4-point derivation ($k=4$, $\Delta_4(C_7^{\boxtimes 3})$)

For $k=4$, $Q$ ranges over independent subsets with $|Q|\le 2$: $Q=\emptyset$, $Q=\{v\}$
(already present at $k=3$), and **new:** $Q=\{a,b\}$ an independent pair.

- Moment variables: $\nu$ on independent subsets $S\subseteq\mathbb{Z}_7^3$ with $|S|\le4$.
  By translation invariance anchor one point at $0$; by $S_{|S|-1}$-symmetry of $\nu$ the
  variables are the $H_0$-orbits of independent $S\ni0$.
- Pair classes of differences $V\setminus\{0\}$ under $H_0$: multisets of 3 values in
  $\{0,1,2,3\}$ ("absolute coordinate distance"): **20 classes total** =
  1 zero class $+$ 3 nonzero classes adjacent to $0$ + **16 free (non-adjacent) nonzero classes**
  $(0,0,2),(0,0,3),(0,1,2),(0,1,3),(0,2,2),(0,2,3),(0,3,3),(1,1,2),(1,1,3),(1,2,2),(1,2,3),
  (1,3,3),(2,2,2),(2,2,3),(2,3,3),(3,3,3)$.
  (The brief's "$15$" is off by one: $20-1-3=16$.)
- **New PSD conditions:** for each of the 16 independent-pair orbits, one
  $M_{0,w}$ of size $N+1=344$ indexed by $\{\emptyset\}\cup\mathbb{Z}_7^3$:
  $$(M_{0,w})_{\emptyset,\emptyset}=\nu(\{0,w\}),\quad
    (M_{0,w})_{\emptyset,u}=(M_{0,w})_{u,\emptyset}=\nu(\{0,w,u\}),\quad
    (M_{0,w})_{u,v}=\nu(\{0,w,u,v\}),$$
  with repeated entries reducing via $\nu(S\cup\{x\})=\nu(S)$ if $x\in S$ and zero whenever
  any union is non-independent.
- Plus $M_\emptyset$ (entries up to 2-point moments) and $M_0$ (up to 3-point moments),
  already present at $k=3$, and the valid inequalities $\nu\ge0$,
  $\nu(S\cup\{x\})\le\nu(S)$ for all independent $|S|\le3$.

**Exact size of the full $\Delta_4$ system.** Total independent 4-subsets of $C_7^{\boxtimes 3}$:
$348{,}220{,}117$ (exact: $4{,}060{,}876$ anchored at $0$ $\times 343/4$; anchored count
computed by exhaustive bitset enumeration in `counts.py`, saved in `outputs/counts.txt`).
Number of new 4-point variables = exact number of $\Gamma$-orbits:
**22,248** (exact Burnside over $\Gamma=\mathrm{Aut}(C_7^{\boxtimes3})=Z_7^3\rtimes H_0$, order
$16464$: total fixed independent 4-subsets $366{,}291{,}072$, divided by $16464$;
`burnside_n4.py`, `outputs/n4_burnside.json`). (The free-action estimate was $\approx21{,}150$;
the excess is symmetry.) Number of anchored $H_0$-orbits of anchored independent 4-sets:
**86,342** (exact, `outputs/counts.txt`).
The $\Gamma$-orbit count of independent 4-subsets is the number of new scalar variables
(plus 1-point, pair and triple variables).

## 3. Exact $H_0$-reduced block census

`derivation.py` (output `outputs/derivation.txt`) builds the Schur–Weyl/$H_0$ decomposition
of $\mathbb{C}[\mathbb{Z}_7^3]\cong(\mathbb{C}^7)^{\otimes3}$, $\mathbb{C}^7=V_+\oplus V_-$
($\dim V_+=4$, $\dim V_-=3$), blocks indexed by the number $w$ of odd tensor factors and
partitions $\lambda\vdash3-w$, $\mu\vdash w$.

| w | λ | μ | block dim $k_b$ | irrep dim (=multiplicity) |
|---|---|---|---|---|
|0|(3)|()|20|1 (trivial block)|
|0|(2,1)|()|20|2|
|0|(1,1,1)|()|4|1|
|1|(2)|(1)|30|3|
|1|(1,1)|(1)|18|3|
|2|(1)|(2)|24|3|
|2|(1)|(1,1)|12|3|
|3|()|(3)|10|1|
|3|()|(2,1)|8|2|
|3|()|(1,1,1)|1|1|

Exactly **10 blocks**, sizes `[20,20,4,30,18,24,12,10,8,1]`, $\sum \deg\cdot k_b=343$;
distinct-block svec total $1536$; with the extra $\emptyset$ direction in the trivial
block (`+1`: $21\times21$) $1557$; multiplicity-weighted svec total $3810$.
$M_\emptyset$ and $M_0$ each reduce to these 10 blocks (+1 for $\emptyset$ in the trivial
block); by translation invariance $M_\emptyset$ is diagonalized by the Fourier transform
(its PSD content is the sum rule $\sum_v\nu(\{0,v\})=N\nu(\{0\})^2$ plus Fourier
nonnegativity of the pair moment).

**The 16 new pair matrices $M_{0,w}$ are NOT $H_0$-invariant**: the stabilizer of
$\{0,w\}$ in $\Gamma$ is $G_w\cong K_w\times\mathbb{Z}_2$ (pointwise stabilizer
$K_w=\mathrm{Stab}_{H_0}(w)$ times the swap pair reflection $x\mapsto w-x$). Exact orders
$|G_w|=2|\mathrm{Stab}_{H_0}(w)|$ (from `outputs/derivation.txt`, `derivation.py`):

| pair class | $|G_w|$ | pair class | $|G_w|$ |
|---|---|---|---|
|(0,0,2)|16|(0,0,3)|16|
|(0,1,2)|4|(0,1,3)|4|
|(0,2,2)|8|(0,2,3)|4|
|(0,3,3)|8|(1,1,2)|4|
|(1,1,3)|4|(1,2,2)|4|
|(1,2,3)|2|(1,3,3)|4|
|(2,2,2)|12|(2,2,3)|4|
|(2,3,3)|4|(3,3,3)|12|

`stabilizer_blocks.py` computes, for each $G_w$ acting on the 344 points, the eigenvalue
multiplicity histogram of a generic commutant matrix (generic invariant matrix
$A=\frac1{|G_w|}\sum_g P_g^\top R P_g$); eigenvalue multiplicities are the irrep dimensions
$d_\rho$ and the numbers of clusters of size $d_\rho$ are $\sum_{\rho:d_\rho=d}m_\rho$
(`outputs/stabilizer_blocks_raw.json`). Exact results: for `(0,0,2)` and `(0,0,3)`:
$d=1$:176 clusters, $d=2$:84 clusters; for `(2,2,2)` and `(3,3,3)`: $d=1$:120, $d=2$:112;
for all other 11 classes (orders 4 and 2): 344 simple eigenvalues (abelian $G_w$, so
block sizes are the four/two character multiplicities, not split numerically here).
Individual block sizes $m_\rho$ within a $d_\rho$ class were not fully separated before
the stop order; the histograms are exact, the individual $m_\rho$ split is recorded as
pending.

## 4. Why the full 4-point SDP is intractable as a direct CLARABEL solve

The naive full system has:
- new matrices $M_{0,w}$: 16 matrices of raw size $344\times344$; even after exact
  $G_w$-reduction the generic classes have $G_w$ of order 2–4, so blocks are of order
  $m_\rho\sim 84$–$173$ (the abelian order-4 classes give four blocks summing to 344;
  e.g. the swap $\mathbb{Z}_2$ gives blocks 173 and 171);
- per generic pair matrix the svec row count is $\sim\sum m_\rho(m_\rho+1)/2 \approx 3\cdot10^4$;
  across 16 orbits $\sim 5\cdot10^5$ dense PSD rows, coupled to $\sim 21{,}000$ new
  4-point variables (the linear maps are also densely populated: each $M_{0,w}$ entry is
  a 4-point moment).
A direct CLARABEL/SCS solve of this full system was therefore **not attempted**; the
round-1 stop order arrived before a tractable $H_0$-symmetrized sub-relaxation could be
assembled and solved. No numerical value for $\Delta_4(C_7^{\boxtimes3})$ is claimed.

## 5. Tractable $H_0$-invariant sub-relaxation (derived, not solved)

A valid relaxation that reuses the same 10 $H_0$ blocks: for each free pair orbit $o$,
average over $w\in o$ and impose
$$S_o:=\sum_{w\in o}M_{0,w}\succeq0\qquad(\text{valid since each }M_{0,w}\succeq0).$$
$S_o$ is $H_0$-invariant, so it block-diagonalizes into the same 10 blocks
(trivial block $21\times21$ including $\emptyset$, others as in the table; svec total
$1557$ per orbit). Together with $M_\emptyset,M_0$ this is a finite 4-point relaxation
$\Delta_4^{H_0\text{-avg}}$ satisfying
$\alpha(C_7^{\boxtimes3})\le\Delta_4\le\Delta_4^{H_0\text{-avg}}\le\Delta_3$.
Whether it is strictly below 35.127881 is **open here** (not computed). An exact
$\Delta_4$ answer would need either the full pair-stabilizer blocks or this averaged
relaxation solved and dual-certified.

## 6. Bucket-27 asymptotic screening and what would be needed

- The $k=4$ bound is still a **fixed-level** Terwilliger/Lasserre bound: its localizers are
  indexed by pairs $Q$ ($|Q|=2$), and the moment data are only up to 4-point correlations.
  Bucket 27's fixed-level mechanism applies: conditioning on $O(1)$ vertices deletes only
  a $O((3/7)^d)$ fraction of $\mathbb{Z}_7^d$ vertices (for the 3-point localizer
  $1-(3/7)^d$), so any fixed-$k$ bound is forced up to $\vartheta(C_7)^d$ up to a
  $(1-O((3/7)^d))$ factor; empirically the ratio of fixed-level bounds to $\vartheta^d$
  climbs to 1 (Bucket 27: 0.9043→0.9321→0.9620→1.0000 for $d=1..4$).
- Therefore even if $\Delta_4(C_7^{\boxtimes3})<35.127881$ were established, it can only be a
  **finite-$d$ ceiling** (possibly below $\vartheta^3=36.517283$), never an asymptotic
  improvement.
- **No submultiplicative gap is available at fixed level:** the $k$-point SDP does not
  carry a Kronecker/strong-product closure compatible with its PSD localizers (the direct
  $k=3$ values already show the ratio approaching 1, not a multiplicative family).
  To get an asymptotic improvement one needs a mechanism depending on $d$: e.g. the level
  $k=k(d)$ growing with $d$ (so that conditioning deletes a non-vanishing fraction /
  captures an unbounded number of vertices), or a non-fixed-level algebraic/PSD
  certificate with proven $\boxtimes$-multiplicativity. Fixed $k=4$ alone is screened out
  by Bucket 27's kill.

## 7. Evidence files (all under this directory)

- `derivation.py`, `outputs/derivation.txt` — exact $H_0$ block table and $G_w$ orders.
- `counts.py`, `outputs/counts.txt`, `outputs/counts.json` — anchored counts (valid) and
  explicit note of two invalidated intermediate fields.
- `stabilizer_blocks.py`, `outputs/stabilizer_blocks_raw.json` — commutant eigen-multiplicity
  histograms for the 16 pair classes.
- `burnside_n4.py`, `outputs/n4_burnside.json` — exact Burnside orbit count: 22,248
  $\Gamma$-orbits of independent 4-subsets (total fixed 366,291,072 / 16,464).
- `submission.json` — structured record.
