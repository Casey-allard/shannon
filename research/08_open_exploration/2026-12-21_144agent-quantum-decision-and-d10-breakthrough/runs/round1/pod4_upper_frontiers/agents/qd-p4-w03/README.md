# qd-p4-w03 — Fractional Haemers over $\mathbb{F}_5$ at strong-power blowup $k\ge 3$

**Agent:** `qd-pod4/qd-p4-w03` (Pod 4 upper frontiers)
**Write scope:** this directory only.
**Verdict: KILL — CLOSED by Bucket 16 + Bucket 28 / Bukh–Cox multiplicativity; no open survivor.**
No fraction of the mechanism can dip below $\vartheta(C_7)^k$; finite-$k$ fractional Haemers values are pinned exactly to $(7/2)^k$.

---

## 1. Assignment and one-line result

Assignment: screen the fractional Haemers bound over $\mathbb{F}_5$ at strong-product blowups $k\ge 3$ against

* **Bucket 16** — exact field-independent proof $\mathcal H_f^{\mathbb F}(C_7)=7/2$ (subspace-intersection/submodularity argument);
* **Bucket 28 / Bukh–Cox** — multiplicativity of the fractional Haemers bound under the strong product;

re-derive multiplicativity; independently verify the $k=1$ certificate over $\mathbb F_5$ with explicit exact fitting matrices and $\mathbb F_5$ ranks; certify $(7/2)^k$ versus $\vartheta(C_7)^k$ for $k=3,4$; decide whether finite-$k$ values can dip below $\vartheta(C_7)^k$; and screen characteristic-5 / block-size / asymmetric variants for closure breaks with validity/submultiplicativity checks. (Do **not** re-run non-symmetric Haemers minrank on $C_7^{\boxtimes 2}$; it was not run.)

Result: for every $k\ge 1$,
$$\mathcal H_f^{\mathbb F_5}\!\left(C_7^{\boxtimes k}\right)=\left(\frac72\right)^k=3.5^k \;>\; \vartheta(C_7)^k .$$
Explicit exact certificates are given for $k=1,2,3,4$. At $k=3$: block size $D=8$, rank $343$ over $\mathbb F_5$, value $343/8=42.875>\vartheta^3<36.517284$. At $k=4$: $D=16$, rank $2401$, value $2401/16=150.0625>\vartheta^4<121.152194$. The mechanism is already closed and cannot move the corridor.

---

## 2. Screen against the closed buckets

| Closed item | What it already proves | This audit |
|---|---|---|
| **Bucket 16** (fractional/non-commutative Haemers; `cycle21 A21.1`, exp107) | $\mathcal H_f^{\mathbb F}(C_{2m+1})=(2m+1)/2$ for **every** field $\mathbb F$ (char 0 or $p$) and every blowup; in particular $C_7\mapsto 7/2$ | Re-verified the $\mathbb F_5$ certificate explicitly ($d=2$, rank $7$, exact blocks) and the field-independent lower-bound combinatorics (§3). No field dependence, no characteristic-5 drop. |
| **Bucket 28 / Bukh–Cox Theorem 3** | $\mathcal H_f^{\mathbb F}(G\boxtimes H)=\mathcal H_f^{\mathbb F}(G)\mathcal H_f^{\mathbb F}(H)$ (multiplicative, unlike Haemers minrank); hence $\mathcal H_f^{\mathbb F}(C_7^{\boxtimes k})=(7/2)^k$ | Re-derived both directions from the definition (§4). Explicit Kronecker certificates for $k=1,2,3,4$; exact ranks over $\mathbb F_5$. |
| **Buckets 1–37 (general)** | No other fractional-Haemers escape exists in the ledger | Mechanism is fully inside Bucket 16/28, so it is closed; no new assumption is broken. |
| **exp168–173** | — | **Not present in this checkout.** No files named `*exp168*`…`*exp173*` exist; only `COMMON_BRIEF.md`/`TARGETS.md` mention the labels. Treated as unavailable; verdict rests only on Bucket 16/28 + direct exact computation. |

**Assumption that would have to break for an open survivor:** none was found. The only escape candidates are (i) $\mathcal H_f^{\mathbb F_5}(C_7)<7/2$ (false, field-independent lower bound), (ii) multiplicativity failing (false, re-derived below), or (iii) a finite-$k$/$d$ value below the infimum (impossible: every finite ratio is $\ge$ the infimum, which is attained at $d=2^k$). The only tested "relaxation" that drops below $\alpha$ is invalid (Gate-1 validity failure, §5.4).

---

## 3. $k=1$: explicit $\mathbb F_5$ fractional-Haemers certificate and lower bound

### 3.1 Explicit construction
For $C_7[\overline{K_d}]$ (copies $(v,i)$, $v\in\mathbb Z_7$, $i\in\{0,\dots,d-1\}$), take the clique cover
$$\{(v,2t),(v+1,2t+1)\}\quad (t=0,\dots,\lfloor d/2\rfloor-1,\; v\in\mathbb Z_7)$$
plus, when $d$ is odd, the matching $\{(0,d-1),(1,d-1)\},\{(2,d-1),(3,d-1)\},\{(4,d-1),(5,d-1)\}$ and the singleton $\{(6,d-1)\}$.
Let $B_d$ be the $(7d)\times\lceil 7d/2\rceil$ 0/1 incidence matrix and $M_d=B_dB_d^{\mathsf T}$. Then $M_d$ is a $d$-representation of $C_7$: every diagonal $d\times d$ block is $I_d$ and every non-edge block is $0$.

Explicit $k=1$ certificate over $\mathbb F_5$: **$d=2$**, $M_2$ is $14\times14$ (below), $\operatorname{rank}_{\mathbb F_5}(M_2)=7$, so
$$\mathcal H_f^{\mathbb F_5}(C_7)\le \frac{\operatorname{rank}(M_2)}{2}=\frac72.$$
For $d=1$, the same construction gives a $7\times7$ fitting matrix of rank $4$ over $\mathbb F_5$.

```
M_2 (rows/cols ordered (v,i): (0,0),(0,1),(1,0),(1,1),...,(6,1)):
10010000000000
01000000000010
00100100000000
10010000000000
00001001000000
00100100000000
00000010010000
00001001000000
00000000100100
00000010010000
00000000001001
00000000100100
01000000000010
00000000001001
```
(The matrix is the same as `M` in `certificates/c7_f5_d2_fractional_certificate.json`; its exact factor $B_2$ is also stored there.)

Exact checks performed (`verify_f5_fractional_haemers.py`):
* $M_2$ fits $C_7$ as a 2-representation: all 7 diagonal $2\times2$ blocks are $I_2$; all off-diagonal blocks on non-edges are zero.
* $\operatorname{rank}_{\mathbb F_5}(M_2)=7$ by exact integer Gaussian elimination; also over $\mathbb Q$, $\mathbb F_2,\mathbb F_3,\mathbb F_7,\mathbb F_{11}$ rank $=7$.
* $B_2^{\mathsf T}B_2=2I_7$ over $\mathbb F_5$ (factor rank $7$).

### 3.2 Lower bound (field-independent)
Using the equivalent $(n,d)$-representation ($A_v,B_v\in\mathbb F^{n\times d}$, $A_v^{\mathsf T}B_v=I_d$, $A_u^{\mathsf T}B_v=A_v^{\mathsf T}B_u=0$ on non-edges), let $X_v=\operatorname{col}(A_v)$, $\dim X_v=d$. For $C_7$ take the adjacent pair $(a,b)=(5,6)$:
* $J=\{1,3\}$ is independent and non-adjacent to both $a,b$; hence $\bigoplus_{x\in J}X_x\subseteq X_a\cap X_b$ (after dualizing, equivalently $\bigoplus\mathcal U_x\subseteq\widetilde{\mathcal W}_a\cap\widetilde{\mathcal W}_b$) and $\dim(X_a\cap X_b)\ge 2d$.
* $I=\{0,2,4\}$ is independent and every $y\in I$ is non-adjacent to at least one of $a,b$; hence $\dim(X_a+X_b)\ge 3d$.
* $\dim(X_a\cap X_b)+\dim(X_a+X_b)=2d$ gives $2(n-d)\ge 5d$, i.e. $n\ge \lceil 7d/2\rceil$.

This is exactly the Bucket-16/`cycle21 A21.1` argument; it uses only dimension and non-degeneracy of the dot product, so it holds over **every** field including $\mathbb F_5$. The script re-checks the independent-set/adjacency combinatorics (`J`, `I`, `(a,b)=(5,6)`). Together with the explicit certificate:
$$\boxed{\mathcal H_f^{\mathbb F_5}(C_7)=\frac72.}$$

---

## 4. Re-derivation of multiplicativity (Bukh–Cox Theorem 3)

Let $\mathcal M_{\mathbb F}^d(G)$ be the $d$-representations of $G$ over $\mathbb F$ (diagonal blocks $I_d$, non-edge blocks $0$), and $\mathcal H_f(G)=\inf_d\min_{M\in\mathcal M^d(G)}\operatorname{rank}(M)/d$.

**Upper direction ($\le$).** If $M\in\mathcal M^{d_1}(G)$ and $N\in\mathcal M^{d_2}(H)$, then $M\otimes N\in\mathcal M^{d_1d_2}(G\boxtimes H)$: diagonal blocks are $I_{d_1}\otimes I_{d_2}=I_{d_1d_2}$, and for a non-edge $((u,x),(v,y))$ in $G\boxtimes H$ either the $G$- or the $H$-coordinate is a non-edge, making the corresponding block zero. Since $\operatorname{rank}(M\otimes N)=\operatorname{rank}(M)\operatorname{rank}(N)$,
$$\mathcal H_f(G\boxtimes H)\le \mathcal H_f(G)\mathcal H_f(H).$$

**Lower direction ($\ge$).** Let $M\in\mathcal M^d(G\boxtimes H)$. For $u,v\in V(G)$ let $[M]_{uv}$ be the submatrix of $M$ consisting of all blocks $M_{(u,x),(v,y)}$, $x,y\in V(H)$; it has size $(|V(H)|d)\times(|V(H)|d)$.
* For every fixed $u$, $[M]_{uu}$ is a $d$-representation of $H$ (its $xy$-blocks are $M_{(u,x),(u,y)}$), so $\operatorname{rank}([M]_{uu})\ge d\,\mathcal H_f(H)$. Set $r=\min_u\operatorname{rank}([M]_{uu})\ge d\,\mathcal H_f(H)$.
* If $u\ne v$ is a non-edge of $G$, then $(u,x)\not\sim(v,y)$ in $G\boxtimes H$ for all $x,y$, so $[M]_{uv}=[M]_{vu}=0$. Thus $M$, viewed as a block matrix with blocks $[M]_{uv}$, is a **rank-$r$ representation** of $G$.
* Proposition 7 of Bukh–Cox (rank-$r$ representation $\Rightarrow$ $\mathcal H_f(G)\le\operatorname{rank}(M)/r$): choose an $r\times r$ full-rank submatrix of each diagonal block $M_{vv}$, restrict, and clear each resulting diagonal block to $I_r$ by row operations supported on the same vertex block. The resulting uniform $r$-representation has rank at most $\operatorname{rank}(M)$. Hence $\mathcal H_f(G)\le \operatorname{rank}(M)/r$.
* Combine: $\mathcal H_f(G)\mathcal H_f(H)\le\frac{\operatorname{rank}(M)}{r}\cdot\frac{r}{d}=\frac{\operatorname{rank}(M)}{d}$. Taking the infimum over $M,d$ gives $\mathcal H_f(G)\mathcal H_f(H)\le\mathcal H_f(G\boxtimes H)$.

Therefore $\mathcal H_f(G\boxtimes H)=\mathcal H_f(G)\mathcal H_f(H)$ over any field. This matches the published theorem [B. Bukh, C. Cox, *On a fractional version of Haemers' bound*, IEEE Trans. Inf. Theory 65(6), 2019; arXiv:1802.00476, Theorem 3].

**Consequence:**
$$\mathcal H_f^{\mathbb F_5}(C_7^{\boxtimes k})=\left(\mathcal H_f^{\mathbb F_5}(C_7)\right)^k=\left(\frac72\right)^k\qquad(k\ge 1).$$

For completeness, the lower-bound part of Proposition 4 (Bukh–Cox) gives $\mathcal H_f^{\mathbb F}(C_{2m+1})\ge m+\tfrac12$ for every field, so no finite-field/characteristic subtlety remains.

---

## 5. Certificates and exact verification for $k=1,2,3,4$

Base: $M=M_2\in\mathcal M^{2}(C_7)$ over $\mathbb F_5$, $\operatorname{rank}(M)=7$. Its $k$-th ordered Kronecker power $M^{\otimes k}$ (rows grouped by vertex tuple $u\in\mathbb Z_7^k$ and block tuple $b\in\{0,1\}^k$) is a $2^k$-representation of $C_7^{\boxtimes k}$, of size $7^k\cdot 2^k=14^k$, with rank $7^k$.

| $k$ | vertices $7^k$ | block size $D=2^k$ | matrix size | $\operatorname{rank}_{\mathbb F_5}$ | exact ratio | rank evidence |
|---:|---:|---:|---:|---:|---:|---|
| 1 | 7 | 2 | 14 | 7 | $7/2$ | direct Gaussian elimination over $\mathbb F_5$ |
| 2 | 49 | 4 | 196 | 49 | $49/4=12.25$ | direct Gaussian elimination over $\mathbb F_5$ |
| 3 | 343 | 8 | 2744 | 343 | $343/8=42.875$ | exact Gram/Kronecker identity (below) |
| 4 | 2401 | 16 | 38416 | 2401 | $2401/16=150.0625$ | exact Gram/Kronecker identity (below) |

**Fitting checks (exact, integer):**
* For $k=1,2$ the full $M^{\otimes k}$ was constructed entrywise and every diagonal block checked equal to $I_{D}$ and every non-edge block checked equal to $0$ (exhaustive over all $7^{2k}$ ordered vertex pairs).
* For all $k\le 4$ the zero-block pattern was checked exhaustively at vertex-pair level: block $(u,v)$ is zero iff $\exists i$ with $u_i\ne v_i$ non-adjacent in $C_7$; this matches the strong-product non-adjacency matrix $7^k\times7^k$. Diagonal blocks are $I_D$ by the tensor product of the base diagonal blocks $I_2$. Base zero-block pattern is exactly the non-adjacency pattern of $C_7$.
* **Rank identity for all $k$:** $M^{\otimes k}=B^{\otimes k}(B^{\otimes k})^{\mathsf T}$ and
  $$(B^{\otimes k})^{\mathsf T}B^{\otimes k}=(B^{\mathsf T}B)^{\otimes k}=(2I_7)^{\otimes k}\equiv 2^k I_{7^k}\pmod 5,$$
  with $2^k\not\equiv0\pmod 5$ ($k=3$: $2^3=3$; $k=4$: $2^4=1$). Hence $B^{\otimes k}$ has full column rank $7^k$, and $\ker((B^{\otimes k})^{\mathsf T})\cap\operatorname{im}(B^{\otimes k})=\{0\}$ because $C^{\mathsf T}C$ is invertible for $C=B^{\otimes k}$; so $\operatorname{rank}(M^{\otimes k})=7^k$ exactly over $\mathbb F_5$.

**Comparison with $\vartheta(C_7)^k$ (exact rational intervals).**
Let $\rho=2\cos(\pi/7)\approx1.801937735804838$, the unique root of $x^3-x^2-2x+1$ in $(1.78,1.81)$. Then $\vartheta(C_7)=7\rho/(2+\rho)$ (equivalently the root of $x^3+7x^2-49x+49$ near $3.3176672074$). Bisection with exact `Fraction` arithmetic gives $\rho\in[1.801937735804838\ldots]$ (width $<10^{-18}$) and hence:

| $k$ | $\vartheta(C_7)^k$ exact interval (approx.) | $(7/2)^k$ | strict gap $(7/2)^k-\vartheta^k$ |
|---:|---|---:|---:|
| 1 | $[3.3176672073940950,\;3.3176672073940954]$ | $3.5$ | $>0.182333$ |
| 2 | $[11.006915699018135,\;11.006915699018135]$ | $12.25$ | $>1.243084$ |
| 3 | $[36.51728326918373,\;36.51728326918373]$ | $42.875$ | $>6.357717$ |
| 4 | $[121.1521932052919,\;121.1521932052919]$ | $150.0625$ | $>28.910307$ |

All comparisons are certified by exact `Fraction` inequalities (the JSON stores the full rational endpoints/gaps); no float-only claim is made.

**Plain Haemers minrank consequence:** for every field, $\operatorname{minrk}_{\mathbb F}(C_7^{\boxtimes k})\ge\lceil(7/2)^k\rceil$ (since minrank is the $d=1$ value and $\mathcal H_f$ is the infimum). Thus $k=2:\ge13$ (matches Bucket 28), $k=3:\ge43$, $k=4:\ge151$ — all far above $\vartheta(C_7)^3<36.52$, $\vartheta(C_7)^4<121.16$.

### Decision: can finite-$k$ values dip below $\vartheta(C_7)^k$?
**No.** For every $k\ge1$, exact multiplicativity gives $\mathcal H_f^{\mathbb F_5}(C_7^{\boxtimes k})=(7/2)^k>\vartheta(C_7)^k$. Every finite-block-size $d$ ratio for $C_7^{\boxtimes k}$ is $\ge$ this infimum, and the value is attained at $d=2^k$. The only way a valid upper bound could dip is if one evaluated a *different, weaker* parameter (e.g. relaxed diagonal normalization, below), which then fails Gate 1 validity.

---

## 6. Variant screen (`screen_variants.py`, exact $\mathbb F_5$ arithmetic)

1. **Characteristic-5 / prime-field screen.** For $d=1,\dots,6$, the clique-cover matrix $M_d$ has rank $\lceil7d/2\rceil$ over every tested field $\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_{11}$ and $\mathbb Q$: ranks `4,7,11,14,18,21` for $d=1..6$. $B_d^{\mathsf T}B_d$ is diagonal with entries in $\{1,2\}$ (never divisible by 5) and determinant $\not\equiv0\pmod5$. No characteristic-5 rank drop.
2. **Block-size screen.** Ratios $\lceil7d/2\rceil/d$ for $d=1..16$: minimum $7/2$, attained exactly at even $d$; all odd $d$ are strictly larger. No finite $d$ value dips below $7/2$.
3. **Asymmetric / non-symmetric fits.** Taking a block-diagonal shear $S$ over $\mathbb F_5$ (e.g. $S_0=\begin{pmatrix}1&1\\0&1\end{pmatrix}$ on one vertex block) gives $M'=SMS^{-1}$ that still fits $C_7$ as a $2$-representation, has $\operatorname{rank}_{\mathbb F_5}(M')=7$, and is **non-symmetric**. Factoring $M'=UW^{\mathsf T}$ gives an explicit asymmetric $(n,d)$-representation with $U\ne W$, $\operatorname{rank}U=\operatorname{rank}W=7$. The lower-bound proof never uses symmetry, so asymmetry does not lower the rank; ratio stays $7/2$.
4. **Block-relaxed / mismatched-normalization variant (invalid).** If diagonal blocks are only required to have rank $\ge1$ while the denominator remains $d$, then for $d=2$ take $M_{\mathrm{rel}}=M_1\otimes E_{11}$ (pad each entry of the $d=1$ rank-4 fitting matrix into a $2\times2$ block with a single $1$). Diagonal blocks are $\operatorname{diag}(1,0)$ (not $I_2$), non-edge blocks are zero, and $\operatorname{rank}_{\mathbb F_5}(M_{\mathrm{rel}})=4$, giving ratio $4/2=2<\alpha(C_7)=3$. This violates validity ($\alpha\le\phi$), so it is **not** a legitimate upper bound and cannot be a spectral point. (This is exactly the type of closure break the identity-block normalization is designed to stop.)
5. **Multiplicativity upper-direction checks.** Ordered Kronecker product of the $\mathbb F_5$ certificates: $C_5\boxtimes C_7$ has an explicit $d=4$ certificate of rank $35$, ratio $35/4=(5/2)(7/2)$; $C_5^{\boxtimes2}$ rank $25$, ratio $25/4=(5/2)^2$. Both fit their strong products exactly.
6. **Submultiplicativity / validity screen.** For every valid variant tested the bound stays $\ge\Theta$ and multiplicative; the variant that breaks the value (item 4) fails validity. No submultiplicative, valid bound below $(7/2)^k$ was found.

---

## 7. Calibration

| Calibration | Value / check |
|---|---|
| $C_5$ fractional Haemers over $\mathbb F_5$ | explicit $d=2$ certificate rank $5$ $\Rightarrow 5/2>\sqrt5=\vartheta(C_5)$; matches Bucket 16 |
| $C_5$ fit checks | diagonal $2\times2$ blocks $I_2$, non-edge blocks $0$ |
| Fields / rank consistency | $d=1..8$: ranks $4,7,11,14,18,21,25,28$ over $\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7,\mathbb F_{11},\mathbb Q$ |
| $d=1$ Haemers bound on $C_7$ | explicit $7\times7$ $M_1$ rank $4$ over $\mathbb F_5$, $\ge\lceil7/2\rceil$ ✓ |
| Strong-power certificates | $k=1,2$ direct ranks $7,49$; $k=3,4$ exact Gram ranks $343,2401$ |
| $\vartheta(C_7)$ exact check | $\rho$ root of $x^3-x^2-2x+1$; $\vartheta=7\rho/(2+\rho)$ root of $x^3+7x^2-49x+49$; exact interval comparison |
| $C_5\boxtimes C_7$, $C_5^{\boxtimes2}$ | exact Kronecker ranks $35$, $25$; ratios $35/4$, $25/4$ |

---

## 8. Evidence files (all under this directory)

* `verify_f5_fractional_haemers.py` — main exact certificate/audit script (pure integer/`Fraction`, no floats for claims).
* `screen_variants.py` — characteristic-5 / block-size / asymmetric / invalid-relaxation / product screens.
* `outputs/verify_f5_fractional_haemers_log.txt` — captured stdout of the main script.
* `outputs/verify_f5_fractional_haemers_results.json` — machine-readable main results (all ranks, matrices, exact intervals).
* `outputs/screen_variants_log.txt` — captured stdout of the variant screen.
* `outputs/screen_variants_results.json` — machine-readable variant screen.
* `certificates/c7_f5_d2_fractional_certificate.json` — explicit $d=2$ certificate ($B_2$, $M_2=B_2B_2^{\mathsf T}$, rank $7$, fit checks).
* `certificates/c7_strong_powers_f5_kronecker_certificates.json` — $k=1..4$ Kronecker certificate metadata, exact ranks/ratios/Gram proof.
* `submission.json` — structured submission.
* `README.md` — this report.

### Reproduction
```bash
cd "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w03"
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_f5_fractional_haemers.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error screen_variants.py
```
Both exit 0, produce no `__pycache__`, no binaries, no warnings. The helper import in `screen_variants.py` uses the local `verify_f5_fractional_haemers.py`; no other repository file is modified.

---

## 9. Limitations / honest scope

* This is a **closure screen + independent exact re-verification**, not a new theorem: Bucket 16 and Bukh–Cox already imply the conclusion. The contribution here is exact $\mathbb F_5$ certificates, re-derivation, and explicit variant screening.
* Dense Gaussian elimination for $\mathbb F_5$ ranks was run for $k=1,2$ only ($14\times14$, $196\times196$). For $k=3,4$ the ranks $343,2401$ are proved by the exact Gram/Kronecker identity; no dense $2744\times2744$ or $38416\times38416$ elimination was performed (not needed for an exact proof).
* Fitting checks for $k=3,4$ are exhaustive at the vertex-pair zero-pattern level plus the tensor-product diagonal identity; they do not enumerate every nonzero entry of the $2744\times2744$/$38416\times38416$ matrices (which is unnecessary for the block conditions).
* The asymmetric screen is constructive/counterexample-level for the non-symmetric fits and proof-level for the universal lower bound; it is not an exhaustive search over all matrices over $\mathbb F_5$ for $d\ge2$. The only invalid variant is explicitly demonstrated by a small exact matrix.
* Non-uniform per-vertex block sizes with nonstandard normalizations were not exhaustively enumerated; standard rank-$r$ representations are equivalent to $\mathcal H_f$ (Proposition 7), and the relaxed-diagonal variant is explicitly shown invalid.
* `exp168–173` are **not present** in this checkout; the screen could only use Buckets 1–37 and prior repository sources. No other pods' Round-1 outputs were read.
* Only $\mathbb F_5$ (with $\mathbb F_2,\mathbb F_3,\mathbb F_7,\mathbb F_{11},\mathbb Q$ calibration) was computed; the exact universal lower bound makes the result field-independent.

**Final verdict: KILL — the fractional Haemers mechanism over $\mathbb F_5$ at blowup $k\ge3$ is closed (Bucket 16 + Bucket 28 / Bukh–Cox), with $\mathcal H_f^{\mathbb F_5}(C_7^{\boxtimes k})=(7/2)^k>\vartheta(C_7)^k$ for all $k\ge1$; no open survivor.**
