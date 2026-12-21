# p1a-w3 — PO-1 closed-walk FCC: exact tensor-closure and co-homomorphism refutations

Round 2, workstream PO-1 (`runs/round2/po1_closedwalk_fcc/`), agent `p1a-w3`.
Status: **REFUTED / killed**. Artifacts finalized after the lead's stand-down order;
no counterexample search is ongoing.

## Verdict

For the Round-1 object
$$C(G)=D_{w(G)}\operatorname{QSTAB}(G)^\circ\cap\operatorname{STAB}(G)^\circ,\qquad
w_v(G)=c_4(v,G)^3c_5(v,G)^{-2.23},\quad c_j(v,G)=((I+A_G)^j)_{vv},$$
both global axioms needed for a Vrana spectral point fail **explicitly and exactly**:

1. **Tensor closure fails:** for $G=H=C_7$ there are rational $b,c\in C(C_7)$ and an independent 10-set $J\subset C_7\boxtimes C_7$ with
   $$\sum_{(u,v)\in J} b_u c_v=\frac{40729}{40000}=1.018225>1.$$
   Hence $b\otimes c\notin C(C_7\boxtimes C_7)$ and $C(C_7)\otimes C(C_7)\not\subseteq C(C_7^2)$.
2. **Co-homomorphism contravariance fails:** $C_7\to C_5$, $i\mapsto i\bmod5$, is a homomorphism of complements witnessing $\overline{C_7}\le C_5$. The rational vector $b=(979/1000,979/1000,0,0,0)\in C(C_5)$ pulls back to a vector on $\overline{C_7}$ whose mass on the independent pair $\{5,6\}$ is
   $$\frac{979}{500}=1.958>1,$$
   violating $\operatorname{STAB}(\overline{C_7})^\circ$. Thus $f^*b\notin C(\overline{C_7})$.

Independently (lead report, gate v7), monotonicity of $\phi$ itself already fails on
small graphs: $P_3\le\bar K_2$ but $\phi(P_3)=2.43698>2=\phi(\bar K_2)$;
$C_4\le\bar K_2$ but $\phi(C_4)=2.06851>2$; $P_6\le\bar K_3$ but
$\phi(P_6)=3.37372>3$; $P_6\le C_7$ but $\phi(P_6)=3.37372>3.27860=\phi(C_7)$.
These are audited separately in `runs/round2/refutation_audit/p1a-w3/`.

## Exact rational witness I: tensor closure on $C_7\boxtimes C_7$

- $w(C_7)=19^3/51^{223/100}$. The exact integer inequality
  $19^{300}400^{100}>427^{100}51^{223}$ proves $w(C_7)>w_0:=427/400=1.0675$.
- Let $l=27/200=2w_0-2$ and $h=73/100=5-4w_0$, and set
  $$b=(l,l,l,l,l,h,h),\qquad c=(l,l,h,h,l,l,l).$$
- Membership $b\in C(C_7)$ (and symmetrically $c\in C(C_7)$) is exact:
  - On maximal cliques (edges) of $C_7$, put $\lambda_{\{5,6\}}=265/427$ and
    $\lambda_e=27/427$ on the other six edges. Then $\sum_e\lambda_e=1$ and the
    coverage at every vertex equals $b_v/w_0$ ($292/427$ on $5,6$; $54/427$ on
    the other five). Since $w(C_7)>w_0$, $b_v<w(C_7)\sum_{e\ni v}\lambda_e$, so
    $b\in D_w\operatorname{QSTAB}(C_7)^\circ$. The same argument with the edge
    weights shifted by 2 certifies $c\in D_w\operatorname{QSTAB}(C_7)^\circ$.
  - Every independent set of $C_7$ has size $\le3$; its $b$-mass is at most
    $h+2l=1$ (or $3l=81/200$ if it avoids $\{5,6\}$), so $b\in\operatorname{STAB}(C_7)^\circ$.
    Likewise for $c$.
- Independent set
  $J=\{(0,1),(1,3),(1,5),(2,0),(3,2),(3,5),(4,0),(5,2),(5,4),(6,6)\}$
  is pairwise non-adjacent in $C_7\boxtimes C_7$ (checked exactly in `script.py`).
- The exact mass is $5l^2+4lh+h^2=4w_0^2-8w_0+5=40729/40000>1$.
  (With the exact irrational $W=w(C_7)$, the same functional is
  $4W^2-8W+5=1.0182401699\ldots>1$, matching the independent p1a-addcomb witness.)

Full machine-readable certificate: `witness_C7xC7.json`; exact independent
verification: `verify_witnesses.py` -> `verify_output.json`.

## Exact rational witness II: co-hom contravariance on $\overline{C_7}\le C_5$

- $w(C_5)=19^3/53^{223/100}$. Exact integer checks give
  $19^{300}1000^{100}>979^{100}53^{223}$ and $19^{300}<53^{223}$, i.e.
  $979/1000<w(C_5)<1$.
- $b=(979/1000,979/1000,0,0,0)\in C(C_5)$: the clique edge $\{0,1\}$ carries
  weight $1$, giving coverage $(1,1,0,0,0)$; $b_v=r\cdot$coverage with
  $r=979/1000<w(C_5)$ certifies $D_w\operatorname{QSTAB}(C_5)^\circ$. Every
  independent set of $C_5$ is a singleton or non-adjacent pair with $b$-mass
  $\le r<1$, so $b\in\operatorname{STAB}(C_5)^\circ$.
- $f:C_7\to C_5$, $f(i)=i\bmod5$, maps all seven edges of $C_7$ to edges of $C_5$,
  hence induces $\overline{C_7}\le C_5$.
- Pullback $b\circ f=(r,r,0,0,0,r,r)$ on $\overline{C_7}$ has mass
  $b\circ f(5)+b\circ f(6)=2r=979/500>1$ on the independent set $\{5,6\}$ of
  $\overline{C_7}$ (5 and 6 are adjacent in $C_7$, hence non-adjacent in the
  complement). Therefore $b\circ f\notin C(\overline{C_7})$.

Certificate: `witness_cohom_Cbar7_C5.json`, also independently checked by `verify_witnesses.py`.

## Small graph corners built / verified

`script.py` computes exact integer closed-walk counts $c_4,c_5$, weights $w$,
and the LP value $\phi(G)=1/\max_{b\in C(G)}\min_v b_v$ for
$K_2,K_3,K_4,\bar K_2,P_3,P_6,C_4,C_5,C_7,\overline{C_7}$:

| G | c4 | c5 | w | phi |
|---|---:|---:|---:|---:|
| K2 | 8 | 16 | 1.057018 | 1 |
| K3 | 27 | 81 | 1.091867 | 1 |
| K4 | 64 | 256 | 1.117287 | 1 |
| Kbar2 | 1 | 1 | 1 | 2 |
| P3 | [9,17,9] | [21,41,21] | [0.820689,1.244053,0.820689] | 2.436977 |
| P6 | [9,18,19,19,18,9] | [21,46,51,51,46,21] | varies | 3.373721 |
| C4 | 21 | 61 | 0.966879 | 2.068510 |
| C5 | 19 | 53 | 0.979773 | 2.551611 |
| C7 | 19 | 51 | 1.067528 | 3.278602 |
| Cbar7 | 93 | 451 | 0.969695 | 2.406255 |

Closed forms verified from the vertex enumeration of QSTAB:
$C(C_5)=\{b\ge0:b_i+b_{i+2}\le w(C_5),\ \sum b\le2w(C_5)\}$;
$C(C_7)=\operatorname{STAB}(C_7)^\circ\cap\{\sum b\le2w(C_7)\}$
(QSTAB(C7) has 30 vertices: 0, 7 singletons, 14 stable pairs, 7 stable triples, 1 half-vector).
Products (weights tensor-multiplicative; uniform point is STAB-slack):
$\phi(C_5^2)=6.510717$, $\phi(C_5\boxtimes C_7)=8.365716$,
$\phi(C_7^2)=10.749233$, $\phi(C_7\boxtimes\overline{C_7})=7.889153$,
agreeing with the Round-1 evaluator.

## What is proved / exact / numerical / killed

- **Proved (written proof + exact integer/Fraction certificate):** $C(C_7)\otimes C(C_7)\not\subseteq C(C_7^2)$; co-hom contravariance fails for $\overline{C_7}\le C_5$; validity $C(G)\subseteq\operatorname{STAB}(G)^\circ$ is automatic by definition; tensor multiplicativity of $c_j,w$ follows from $N(G\boxtimes H)=N(G)\otimes N(H)$.
- **Computer-assisted exact:** closed-walk counts, clique/independent-set enumerations, LP $\phi$ values, witness verification (`verify_output.json`).
- **Numerical only:** the supplementary alternating LP/MILP local search table in `output.json` (did not discover the $C_7\times C_7$ witness itself; not a global proof for other pairs).
- **Killed:** `P2-W04-CLOSEDWALK-FCC` as a Vrana spectral point / global corner; PO-1 closure program for this object.

## Files

- `script.py` — deterministic main script; produces `output.json`, `witness_C7xC7.json`, `witness_cohom_Cbar7_C5.json` (~3.4 s).
- `output.json` — exact captured script output.
- `verify_witnesses.py`, `verify_output.json` — independent exact Fraction/integer verifier.
- `witness_C7xC7.json`, `witness_cohom_Cbar7_C5.json` — certificates.
- `STAND_DOWN.md` — stand-down note after lead cancellation.
- `submission.json` — machine-readable submission.
- `explore.py`, `explore_round2.out` — early exploration capture (supporting only).
