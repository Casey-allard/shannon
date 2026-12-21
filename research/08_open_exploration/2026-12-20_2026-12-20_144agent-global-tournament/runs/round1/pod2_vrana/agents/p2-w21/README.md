# p2-w21 — `entropic_channel`: channel/entropy functionals with graph-dependent cost tilts

**Agent:** `p2-w21` · **Pod:** `pod2_vrana` · **Subteam:** `entropic_channel`
**Status:** killed / no valid spectral point below $\vartheta(C_7)$; one formal gate-passing false positive retained.

## 1. What was tested

We work in the Vrana convex-corner formulation used in the obstruction map §5:
for each graph $G$ a convex corner $C(G)$ gives
$$F(G,P)=\min_{b\in C(G)}\sum_{v}P_v\log_2\frac1{b_v},\qquad \phi(G)=2^{\max_P F(G,P)}=2^{F(G,u_G)}\ \text{(vertex-transitive $G$)}.$$
Equivalently, with $A(G)=C(G)^*$, $\phi(G)=\max_{a\in A(G)}\sum_v a_v$.
The baseline $C_0(G)=\operatorname{VP}(\bar G)$ is the fractional-clique-cover / graph-entropy corner computing $\bar\chi_f(G)=|V|/\omega(G)$ on vertex-transitive graphs.

Six functionals were defined, implemented, and run through the shared gate (14 keys: original 9 plus `P3,C4,P6,C9,Pet`; verifier observed at `GATE_VERSION 2026-12-20-v6`).

### Candidate table (exact v6 gate outcomes and exact values)

| Candidate dir | Definition (tilt) | $C_5$ | $C_7$ | $\bar C_7$ | $C_7\bar C_7$ | v6 gate | Status |
|---|---|---:|---:|---:|---:|---|---|
| `P2-W21-CLIQUESIZE-TILT-S0081` | $C_s(G)=\downarrow\mathrm{conv}\{|K|^s\mathbf 1_K\}$, $s=0.081$ | 2.363505 | **3.308907** | **2.134666** | 7.063413 | **FAIL** (`P3=1.890804<2`, `C4=1.890804<2`, `P6=2.836206<3`) | killed; P4/validity fail at $K_2$ |
| `P2-W21-ENTROPY-MIXTURE-T0081` | $F_t=(1+t)F_{\chi}-tH$, $t=0.081$ | 2.363505 | **3.308907** | **2.134666** | 7.063413 | **PASS** (all 14 keys) | killed; **P1 fails at $K_2$** |
| `P2-W21-NORMALIZED-CLIQUE-TILT` | $C(G)=\downarrow\mathrm{conv}\{(|K|/\omega(G))^s\mathbf 1_K\}$, $s=1$ | 2.5 | 3.5 | 2.333333 | 8.166667 | FAIL (`gate3.C7`) | killed; P4 fails (4-vertex witness), $C_7>\vartheta$ |
| `P2-W21-DEGREE-PRIOR-TILT` | $w_G(K)=\prod_{v\in K}(\deg_G(v)+1)^{-\lambda}$, $\lambda=0.1$ | 3.114327 | 4.360058 | 3.781532 | 16.487700 | FAIL (monotonicity, 3 submult, gate3) | killed; P2 tensor fails on $K_2\boxtimes K_2=K_4$ |
| `P2-W21-STAB-TH-KL-TILT` | $F_\lambda=(1-\lambda)F_{\mathrm{STAB}}+\lambda F_\theta$, $\lambda=\tfrac12$ | 2.114743 | 3.154838 | 2.054223 | 6.480741 | FAIL (7 checks: $C_7$ lower, all 3 submult, Gate 2, $\bar C_7$, duality) | killed; P2 fails at $C_5\boxtimes C_5$ |
| `P2-W21-FRACTIONAL-CLIQUE-S0000` | $s=0$ baseline $\bar\chi_f$ | 2.5 | 3.5 | 2.333333 | 8.166667 | FAIL (`gate3.C7`) | known spectral point, calibration |

Full 14-key values for every candidate are in each candidate `output.json` and in the agent `output.json`.

## 2. Key findings

### 2.1 Gate-passing non-spectral false positive (smallest falsifier)
`P2-W21-ENTROPY-MIXTURE-T0081` passes the entire v6 Species-2 gate with safe margins:
$C_7=3.3089074086$ (margin $0.0087598$ below $\vartheta(C_7)$), $\bar C_7=2.1346661512$ (margin $+0.0247499$ above $\vartheta(\bar C_7)$), product $7.063413\ge7$, $C_5=2.363505\ge\sqrt5$, $C_5^2$ (graph value) $=5.595=C_5^2$ (product of values), etc., and $P3=2,C4=2,P6=3,C9=4.254310,Pet=4.727011$.

It is nevertheless **not** a Vrana spectral refinement. On $G=K_2$, $C_\chi(K_2)=\operatorname{VP}(\emptyset_2)=[0,1]^2$ has entropy $0$ for every $P$, so
$$F_t(K_2,P)=(1+t)\cdot0-tH(P)=-tH(P).$$
With $P_0=\delta_1$, $P_1=\delta_2$, $P_{\rm mid}=\tfrac12(P_0+P_1)$: $F_t(P_0)=F_t(P_1)=0$ but $F_t(P_{\rm mid})=-t=-0.081<0$, violating **P1 concavity**. Thus the automated gate alone does not exclude non-concave/non-spectral functionals; this is a retained kill with the 2-vertex witness.

### 2.2 Clique-size Gibbs tilt passes old nine-graph checks but fails v6 and P4
For $C_s(G)=\downarrow\mathrm{conv}\{|K|^s\mathbf 1_K\}$ ($s=0.081$), vertex transitivity gives
$$\phi_s(G)=\frac{|V(G)|}{\omega(G)^{1+s}}.$$
It satisfies all original nine-graph inequalities for
$s\in(\log_2(7/\vartheta_7)-1,\ \log_6 7-1)\approx(0.077186,0.086033)$ (at $s=0.081$: $C_7=3.308907$, $\bar C_7=2.134666$, product $7.063413$). But:
- **v6 kills it** on non-vertex-transitive lower bounds: $P_3=2\cdot2^{-s}=1.890804<2$, $C_4=1.890804<2$, $P_6=3\cdot2^{-s}=2.836206<3$.
- **Validity/C4 kills it**: $C_s(K_2)$ contains $(2^s,2^s)=(1.0579,1.0579)$ with coordinates $>1$, outside $\operatorname{STAB}(K_2)^\circ=[0,1]^2$.
- **P4 fails** at $H=K_1$, $G=K_2$ (complement hom is trivial): $F_s(K_1,\delta)=0$ while $F_s(K_2,\delta_v)=-\log_2(2^s)=-s=-0.081<0$.

This is a structurally useful obstruction: bounding clique weights by $\omega(G)$ removes the coordinate overflow but collapses the vertex-transitive values to $\bar\chi_f$ ($C_7=3.5$); any clique-supported tilt with weights $\le1$ has uniform radius $\le\omega(G)/|V(G)|$ and therefore cannot beat $\vartheta(C_7)$.

### 2.3 Normalized clique tilt
$C_s(G)=\downarrow\mathrm{conv}\{(|K|/\omega(G))^s\mathbf 1_K\}$ at $s=1$ satisfies P1–P3 and fixes validity, but its vertex-transitive values are exactly $\bar\chi_f$ ($C_7=3.5>\vartheta(C_7)$), so Gate 3 fails. P4 also fails: let $H$ be the triangle-with-pendant graph (4 vertices, $\omega=3$) and $G=C_7$; the complement homomorphism $\phi(0)=1,\phi(1)=2,\phi(2)=3,\phi(3)=0$ sends the pendant edge $\{0,3\}$ onto the edge $\{0,1\}$ of $C_7$. The generator $\mathbf1_K\in C(C_7)$ for $K=\{0,1\}$ pulls back to $\mathbf1_{\{0,3\}}$, but every $b\in C(H)$ has $b_3\le2/3<1$. Numerically at $P=(1/2,0,0,1/2)$: $F_H(P)=0.584963$ bits while $F_{C_7}(\phi_*P)=0$; P4 violated.

### 2.4 Degree-dependent prior tilt
$w_G(K)=\prod_{v\in K}(\deg_G(v)+1)^{-\lambda}$, $\lambda=0.1$, gives huge uniform values ($C_7=4.360058$). It fails **P2** structurally: on $K_2\boxtimes K_2=K_4$, the tensor of the $K_2$ edge generator satisfies $b\otimes b=4^{-2\lambda}\mathbf1_{\{4\}}$, and the dual certificate $a_v=4^{4\lambda-1}$ over $V(K_4)$ gives $\langle a,b\otimes b\rangle=4^{2\lambda}=1.3195>1$, so $b\otimes b\notin C(K_4)$. It also fails monotonicity $\bar C_7\le C_5$ ($3.7815>3.1143$) and submultiplicativity.

### 2.5 STAB–theta concave entropy interpolation
$F_\lambda=(1-\lambda)F_{\rm STAB}+\lambda F_\theta$ at $\lambda=\frac12$ is concave (P1), satisfies P3 and P4, but **P2 fails** at $C_5\boxtimes C_5$: $F_\lambda(C_5^2,u)=\log_2 5=2.321928$ while $2F_\lambda(C_5,u)=\log_2 2+\log_2\sqrt5=2.160964$ (gap $0.160964$ bits). The endpoint $C_{\rm STAB}(C_5)=\operatorname{STAB}(C_5)^\circ$ has $\alpha(C_5^2)=5>4$ in its primal dual body. Gate also fails the certified $C_7$ lower bound ($3.154838<3.258840$), Gate 2 ($C_5=2.114743<\sqrt5$), the $\bar C_7$ threshold ($2.054223$), complement duality ($6.480741<7$) and all three submultiplicativity checks.

### 2.6 Baseline
$s=0$ reproduces the classical fractional-clique-cover / graph-entropy corner $\operatorname{VP}(\bar G)$ with $C_7=3.5$, $\bar C_7=7/3$; it passes P1–P4 but fails Gate 3. This confirms the clique-generated branch cannot enter the target window (consistent with cycle15 Thm S15.1: Körner entropy / clique-cover channel duals lock $\ge3.5$).

## 3. What is proved vs numerical

- **Exact/structural:** all v6 gate inequalities and the $P3/C4/P6/C9/Pet$ values (exact formulas/LP); the P1 witness for the entropy mixture; the P4/validity witnesses for the clique tilts; the P2 tensor certificate for the degree-prior tilt; the P2 witness for the STAB–theta interpolation; the fractional baseline identity.
- **Numerical (within solver tolerance):** the 4-vertex P4 value gap $0.584963$ bits ($\log_2(3/2)$) for the normalized tilt is computed by SLSQP; the exact structural pullback failure is the rigorous certificate.
- **No claim:** no candidate beats $\vartheta(C_7)$ as a valid spectral point; the certified corridor is unchanged. The sole gate passer is killed by P1 and must not be quoted as a $\Theta(C_7)$ bound.

## 4. Reproduce

From the campaign root `<campaign>`:
```bash
cd runs/round1/pod2_vrana/agents/p2-w21
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
# per candidate (example):
cd <campaign>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/agents/p2-w21/candidates/P2-W21-ENTROPY-MIXTURE-T0081/manifest.json \
  --json-out runs/round1/pod2_vrana/agents/p2-w21/candidates/P2-W21-ENTROPY-MIXTURE-T0081/gate_result.json
```
`script.py` runs in ~1.8 s and writes `output.json` with all 14-key values and the axiom-witness ledger. Each candidate `evaluate.py` is self-contained, deterministic, and well under 60 s.

## 5. Files

- `script.py`, `output.json`, `README.md`, `submission.json`
- `candidates/<CANDIDATE_ID>/{manifest.json,evaluate.py,output.json,gate_result.json}` for the six IDs listed above.
