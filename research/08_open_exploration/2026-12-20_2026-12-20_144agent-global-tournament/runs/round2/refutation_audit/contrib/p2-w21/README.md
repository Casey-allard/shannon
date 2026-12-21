# p2-w21 — refutation audit: independent reproduction of v7 co-hom kills

**Agent:** `p2-w21` · **Pod:** `pod2_vrana` · **Workstream:** `refutation_audit`
**Status:** `refuted` (independent verification; no new candidate)
**Script/output:** [`script.py`](script.py), [`output.json`](output.json) (runs in ~1.0 s, deterministic, exit 0).

## 1. What was verified

### A. `P2-W04-CLOSEDWALK-FCC` — two co-homomorphism violations

For $N(G)=I+A_G$, $c_j(v,G)=((N(G))^j)_{vv}$, $w_v=c_4(v,G)^3 c_5(v,G)^{-2.23}$ (with $2.23=223/100$), corner
$$C(G)=D_{w(G)}\operatorname{QSTAB}(G)^\circ\cap\operatorname{STAB}(G)^\circ,\qquad
\phi(G)=1/\max_{b\in C(G)}\min_v b_v,$$
we independently rebuilt the exact integer closed-walk diagonals and evaluated the defining LP from scratch (maximal cliques, maximal independent sets, variables $\lambda_C,z_v,t$).

**Kernel data (exact integer diagonal of $(I+A)^j$):**

| Graph | $c_4$ per vertex | $c_5$ per vertex |
|---|---|---|
| $P_6$ | `[9,18,19,19,18,9]` | `[21,46,51,51,46,21]` |
| $C_7$ | `[19]*7` | `[51]*7` |
| $\bar K_3$ | `[1,1,1]` | `[1,1,1]` |

**Exact kernel closed forms (70-digit Decimal):**
- $w_0(P_6)=w_5=9^3\cdot21^{-2.23}=0.8206887895048835626\ldots$,
  $w_2(P_6)=w_3=19^3\cdot51^{-2.23}=1.0675280867251489400\ldots$,
  $w_1(P_6)=w_4=18^3\cdot46^{-2.23}=1.1425298376129548693\ldots$.
- $\phi(P_6)=\dfrac{2}{w_0}+\dfrac{1}{w_2}
  =\dfrac{2\cdot21^{2.23}}{9^3}+\dfrac{51^{2.23}}{19^3}
  =3.3737208639109953445\ldots$
- $\phi(C_7)=\dfrac{7}{2w_0(C_7)}
  =\dfrac{7\cdot51^{2.23}}{2\cdot19^3}
  =3.2786022621071583168\ldots$
- $\phi(\bar K_3)=3$ (all weights 1; $C=\text{simplex}$; $\max\min b_v=1/3$).

The independent LP gives `phi(P6)=3.373720863910995` and `phi(C7)=3.2786022621071584`, matching the closed forms to `<1e-12` (primal residual $2.2\times10^{-16}$). A hand-checkable dual certificate for the $P_6$ LP is included: with $I=\{0,2,5\}$, $t=1/(2/w_0+1/w_2)$, $\gamma_v=t/w_v$ on $I$ and 0 elsewhere, $\beta=\gamma$, $\delta=0$, $\alpha=t$, we verify $\sum\gamma=1$, all clique dual slacks $\ge0$, and dual objective $=t$.

**Verified complement-homomorphisms:**
- $P_6\le\bar K_3$: $\phi:\overline{P_6}\to\overline{\bar K_3}=K_3$,
  `(0,0,1,1,2,2)` (colour classes $\{0,1\},\{2,3\},\{4,5\}$, each a $P_6$-edge hence an independent set of $\overline{P_6}$). All $\overline{P_6}$ edges map to $K_3$ edges — verified edge-by-edge.
- $P_6\le C_7$: $\phi:\overline{P_6}\to\overline{C_7}$,
  `(0,0,2,2,4,4)`; every non-edge pair of $P_6$ maps to a non-edge pair of $C_7$ (mod 7 differences are $\pm2,\pm3$). Verified edge-by-edge on all $\overline{P_6}$ edges.

**Violations (strict, both proved by the verified homs + strict inequalities):**
$$ \phi(P_6)=3.3737208639109953\ldots > 3=\phi(\bar K_3),\qquad
   \text{margin}=0.3737208639109953\ldots$$
$$ \phi(P_6)=3.3737208639109953\ldots > 3.2786022621071583\ldots=\phi(C_7),\qquad
   \text{margin}=0.0951186018038370\ldots$$

### B. `P2-W22-MS-QUAD-47` — exact rational violation of $P_6\le\bar K_3$

Definition $q(G)=\min_{x\in\Delta}x^T(I+\tfrac47A_G)x$, $\phi(G)=1/q(G)$.
Exact-Fraction support enumeration over all $63$ nonempty supports gives:
- $q(\bar K_3)=\tfrac13$ at the uniform vector, so $\phi(\bar K_3)=3$ exactly.
- $q(P_6)=\tfrac{61}{201}$ at the unique (up to reflection) minimiser supported on
  $S=\{0,1,2,3,5\}$ with
  $$x=\left(\tfrac{49}{201},\tfrac{7}{67},\tfrac{7}{67},\tfrac{49}{201},0,\tfrac{61}{201}\right),$$
  and $\phi(P_6)=\tfrac{201}{61}=3.2950819672131146\ldots$.
- Exact KKT check: $(Mx)_i=q$ for $i\in S$, and $(Mx)_4-q=\tfrac{440}{1407}-\tfrac{61}{201}=\tfrac{13}{1407}>0$; exact value `x^T M x = 61/201` verified in `output.json`.
- Therefore
  $$\phi(P_6)=\frac{201}{61}>\frac{183}{61}=3=\phi(\bar K_3),\qquad \text{exact margin}=\frac{18}{61}=0.2950819672\ldots$$
  This violates the verified co-homomorphism $P_6\le\bar K_3$.
- A check of $C_7$ by the same exact support enumeration gives $q(C_7)=61/201$ too, so $\phi(P_6)=\phi(C_7)=201/61$ and $P_6\le C_7$ is **not** violated for MS-QUAD; only $P_6\le\bar K_3$ fails (consistent with the redirect).

## 2. Proof-level verdict

Both Round-1 provisional objects are **refuted as valid spectral points**:
- `P2-W04-CLOSEDWALK-FCC` fails co-hom monotonicity at $P_6\le\bar K_3$ (margin $0.3737208639$) and $P_6\le C_7$ (margin $0.0951186018$); the values are reproduced independently by exact closed-walk kernel formulas, a fresh LP, and a dual certificate.
- `P2-W22-MS-QUAD-47` fails co-hom monotonicity at $P_6\le\bar K_3$: $\phi(P_6)=201/61>3=\phi(\bar K_3)$. Exact rational support enumeration and KKT verification supplied.

No Round-1 file was modified and no other agent's evaluator was imported.

## 3. Reproduce

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/contrib/p2-w21
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

## 4. Files

- `script.py` — independent kernel/LP/exact-rational verifier.
- `output.json` — exact captured JSON output (closed forms as 45-digit strings, LP values, hom edge checks, exact Fraction results).
- `submission.json` — machine-readable submission.
- `README.md` — this report.
