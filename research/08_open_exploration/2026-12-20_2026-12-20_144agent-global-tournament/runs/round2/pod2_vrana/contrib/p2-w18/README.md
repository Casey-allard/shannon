# p2-w18 — Round 2 poset/axiom stress test of PO-1 and PO-2

**Verdict: both PO-1 (`P2-W04-CLOSEDWALK-FCC`) and PO-2 (`P2-W22-MS-QUAD-47`) are refuted at proof level by Vrana P4 (co-homomorphism monotonicity).**

| Field | Value |
| :--- | :--- |
| Agent / pod / subteam | `p2-w18` / `pod2_vrana` / `poset_stress` (Round 2) |
| Status | **refuted** (exact rational/integer certificates for the P4 violations) |
| Objects tested | PO-1: `C(G)=D_w QSTAB(G)^o ∩ STAB(G)^o`, `φ=1/max_{b∈C} min_v b_v`, `w_v=c4^3 c5^{-2.23}`; PO-2: `φ(G)=1/min_{x∈Δ} x^T(I+(4/7)A_G)x` |
| Scopes | minimal poset `{K2,P6,C5,C7,Cbar7,C9,Pet}` + complements, gate anchors (`K1,K3,K4,Kbar3,Pbar3,C4,C4bar`), three gate strong products, five disjoint unions |

## 1. Primary proof-level refutation (both objects)

Take the ordinary homomorphism
$$\mathrm{Hom}(P_6,K_2)>0\qquad(\text{exactly }2\text{ maps: }0,2,4\mapsto0,\;1,3,5\mapsto1).$$
With $H=\overline{P_6}$, $G=\overline{K_2}$ this reads $\varphi:\overline H=P_6\to\overline G=K_2$, so Vrana P4 requires
$$\phi(\overline{P_6})\le \phi(\overline{K_2}).$$
Both objects have exact value $\phi(\overline{K_2})=2$ (empty graph on two vertices: `QSTAB=STAB=[0,1]^2`, max-min radius $1/2$; PO-2: $q=1/2$).

- **PO-1:** $\phi_1(\overline{P_6})>2$, proved without trusting LP numerics:
  suppose $\phi_1(\overline{P_6})\le2$, so some $b\in C(\overline{P_6})$ has $b_v\ge1/2$ for all $v$. The five P6 edge sets are independent sets of $\overline{P_6}$, so the $\mathrm{STAB}(\overline{P_6})^\circ$ constraints $b_i+b_{i+1}\le1$ force $b\equiv(\frac12,\dots,\frac12)$. But $b\in D_w\mathrm{QSTAB}(\overline{P_6})^\circ$ would imply $q_v=b_v/w_v$ satisfies $\sum_v q_vx_v\le1$ for every $x\in\mathrm{QSTAB}(\overline{P_6})$. With $x=(0,1,1,0,0,0)\in\mathrm{QSTAB}(\overline{P_6})$ (all maximal-clique sums $\le1$) and the exact closed-walk counts $c_4=[84,51,58,58,51,84]$, $c_5=[364,213,246,246,213,364]$, the integer-root bounds
  $$k_1=\lfloor(213^{223})^{1/100}\rfloor=155699,\qquad k_2=\lfloor(246^{223})^{1/100}\rfloor=214676$$
  give
  $$\sum_v q_vx_v=q_1+q_2\ge \frac{k_1}{2\cdot51^3}+\frac{k_2}{2\cdot58^3}=\frac{14713932341}{12940900956}=1.1370098876\ldots>1,$$
  contradiction. Hence $\phi_1(\overline{P_6})>2=\phi_1(\overline{K_2})$. (LP value: $2.2740261922$.)
- **PO-2:** explicit rational point $x=(\frac3{20},\frac7{20},\frac7{20},\frac3{20},0,0)$ on $\overline{P_6}$ gives exactly
  $$x^T\!\left(I+\tfrac47A_{\overline{P_6}}\right)x=\frac{61}{140}<\frac12,$$
  hence $\phi_2(\overline{P_6})\ge\frac{140}{61}=2.2950819672\ldots>2=\phi_2(\overline{K_2})$.

## 2. All P4 violations found on the 11-graph minimal poset + complements

Exact hom matrix recomputed by bucket elimination (`script.py`, 20 s) and explicit hom maps verified by `is_homomorphism`.

### PO-1 violations (3)
| violated P4 inequality | witness hom (count) | LHS | RHS | excess |
| :--- | :--- | ---: | ---: | ---: |
| $\phi(\overline{P_6})\le\phi(\overline{K_2})$ | $P_6\to K_2$ (2) | 2.2740261922 | 2.0000000000 | +0.2740261922 |
| $\phi(\overline{P_6})\le\phi(\overline{C_9})$ | $P_6\to C_9$ (288) | 2.2740261922 | 2.2387169715 | +0.0353092207 |
| $\phi(P_6)\le\phi(C_7)$ | $\overline{P_6}\to\overline{C_7}$ (168) | 3.3737208639 | 3.2786022621 | +0.0951186018 |

Rule used: $\mathrm{Hom}(A,B)>0\Rightarrow\phi(\overline A)\le\phi(\overline B)$.

### PO-2 violation (1)
| violated P4 inequality | witness hom (count) | LHS | RHS | excess |
| :--- | :--- | ---: | ---: | ---: |
| $\phi(\overline{P_6})\le\phi(\overline{K_2})$ | $P_6\to K_2$ (2) | 2.2950819672 | 2.0000000000 | +0.2950819672 |

## 3. Additional P4 violations on anchors/gate graphs (explicit hom maps checked)

| co-hom inequality | witness hom (map) | PO-1 | PO-2 |
| :--- | :--- | :--- | :--- |
| $\phi(K_2)\le\phi(K_1)$ | $\overline{K_2}\to K_1$: $[0,0]$ | passes ($1\le1$) | **violates** $14/11>1$ |
| $\phi(P_3)\le\phi(\overline{K_2})$ | $\overline{P_3}\to K_2$: $[0,0,1]$ | **violates** $2.4369773605>2$ | passes ($2\le2$) |
| $\phi(C_4)\le\phi(\overline{K_2})$ | $\overline{C_4}\to K_2$: $[0,0,1,1]$ | **violates** $2.0685100893>2$ | passes ($2\le2$) |
| $\phi(P_6)\le\phi(\overline{K_3})$ | $\overline{P_6}\to K_3$: $[0,0,1,1,2,2]$ | **violates** $3.3737208639>3$ | **violates** $201/61=3.2950819672>3$ |
| $\phi(\overline{C_7})\le\phi(C_5)\le\phi(C_7)$ | $C_7\to C_5$: $[0,1,0,1,2,3,4]$; $C_5\to\overline{C_7}$: $[0,2,0,2,4]$ | passes ($2.4063\le2.5516\le3.2786$) | passes ($140/61\le7/3\le201/61$) |

## 4. Validity, strong-product submultiplicativity, P3 additivity

- **Validity** $\phi(G)\ge\alpha(G)$: passes on every tested graph (minimal poset + complements + anchors + three gate products) for both objects.
- **Strong-product submultiplicativity** on the gate products: both pass.
  - PO-1: multiplicative to $<4\times10^{-15}$ on $C_5^{\boxtimes2},C_7^{\boxtimes2},C_7\boxtimes\overline{C_7}$ (values 6.5107165754, 10.7492327931, 7.8891527000).
  - PO-2 exact: $56/11\le49/9$, $7182/671\le40401/3721$, $4956/671\le28140/3721$.
- **P3 additivity** $\phi(G\sqcup H)=\phi(G)+\phi(H)$: verified on $\overline{K_2}=K_1\sqcup K_1$, $C_5\sqcup K_1$, $C_7\sqcup K_1$, $C_5\sqcup C_5$, $C_5\sqcup C_7$ for both (PO-1 to $10^{-15}$; PO-2 exact rationals, with identity $q(G\sqcup H)=q_Gq_H/(q_G+q_H)$ proved).
- **Secondary observation:** PO-1 exceeds the fractional-clique-cover maximum spectral point on $C_5$ (2.5516>2.5), $\overline{C_7}$ (2.4063>7/3), Pet (5.3068>5), $\overline{\mathrm{Pet}}$ (2.6288>2.5); PO-2 exceeds it on $\overline{C_9}$ (2.2951>2.25). This is consistent with the P4 refutations.

## 5. Exact PO-2 rational table (full support stationary enumeration, exact Fraction solves)

`q(K2)=11/14, q(P6)=61/201, q(C5)=3/7, q(C7)=61/201, q(Cbar7)=61/140, q(C9)=61/262, q(Pet)=1/4, q(Kbar2)=1/2, q(Pbar6)=61/140, q(C9bar)=61/140, q(Petbar)=5/12, q(P3)=1/2, q(C4)=1/2, q(Kbar3)=1/3, q(Kbar4)=1/4`, so $\phi=1/q$; for $P_6$ exact stationary minimum is $61/201$ over all 49 positive stationary supports. Values and margins reproduce the gate-v7 numbers.

## 6. Files / reproduction

- `script.py` — self-contained computation; writes `output.json` (~21 s; 20 s is the 11×11 exact hom matrix).
- `output.json` — exact hom matrix, verified witness maps, PO-1/PO-2 value tables, P4 violation lists, exact proofs, validity/submultiplicativity/P3 checks.
- `submission.json` — refutation submission.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`

**Note (Round-2 redirect):** search stopped; these artifacts are the finalized poset/axiom refutations. A short independent reproduction audit is in `runs/round2/refutation_audit/contrib/p2-w18/`.
