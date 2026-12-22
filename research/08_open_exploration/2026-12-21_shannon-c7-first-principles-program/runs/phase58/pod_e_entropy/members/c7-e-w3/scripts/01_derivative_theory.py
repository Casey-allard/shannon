#!/usr/bin/env python3
"""Phase 58 (c7-e-w3): theory Rphi(q) derivatives/row law, C->1 nonsmoothness, simplex boundary KKT, nonconvexity/local minima, sparse mixtures."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
def phi(C):
    C=float(C)
    if C>=1-1e-15:return 0.0
    if C<=1/7+1e-15:return math.log(7)
    best=1e9
    for m in range(1,8):
        if C<1.0/m-1e-12:continue
        for k in range(1,m):
            d2=(C-1.0/m)*m/(k*(m-k))
            if d2<-1e-14:continue
            dl=math.sqrt(max(d2,0.0)); a=1.0/m-k*dl/m; b=a+dl
            if a<-1e-12:continue
            a=max(a,0.0)
            H=-k*(b*math.log(b) if b>0 else 0.0)-(m-k)*(a*math.log(a) if a>0 else 0.0)
            if H<best:best=H
    return best
rows=[]
for d in [1e-2,1e-3,1e-4,1e-5,1e-6,1e-7,1e-8]:
    C=1-d; v=phi(C); asym=.5*d*math.log(2*math.e/d); rows.append((d,v,asym,v/asym))
print("phi near1",rows)
# symmetric second difference of f(t)=t ln(1/t) at t=h, f(0)=0, f(2h)
sec=[]
for h in [1e-2,1e-3,1e-4,1e-5,1e-6]:
    f=lambda t: 0.0 if t<=0 else t*math.log(1/t)
    sd=(f(2*h)-2*f(h)+f(0))/(h*h); sec.append((h,sd,-2*math.log(2)/h))
print("second diff tlog",sec)
out=dict(phi_near1=[dict(delta=d,phi=v,leading_half_delta_ln_2e_over_delta=asym,ratio=v/asym) for d,v,asym,r in rows],
         tlog_second_difference=[dict(h=h,second_diff=sd,asymptotic=-2*math.log(2)/h) for h,sd,asym in sec],
         theory=dict(row_law="p_q(x)=q_{Kx}/|H|, q in Delta343, H=Kperp size7^6; row K_x(x+d)=q_{s+Kd} W_d/Z0, s=Kx, Z0=|H|theta^-9=2.4159773526. For every syndrome r, sum_{d in box:Kd=r}W_d=Z0 (weighted box syndrome sums equal), so row sum over d is sum_r q_r=1 on simplex; derivative dK_x(x+d)/dq_r = W_d/Z0 * 1_{s+Kd=r}, sums1 across r; derivative along sum-zero tangent sums0. p_x=q_s/|H| linear. E[a]=sum_x p_x sum_d K_x(x+d) wt(d) is quadratic in q; target=E[a]ln1/u quadratic.",
                     chain="Prefix probabilities are polynomials (linear/quadratic) in q; conditional C_i(q)=sum p(symbol|prefix)^2 is ratio of quadratic-over-linear forms in q. Rphi(q)=sum_i E_{X~p_q} phi(C_i(q))-target(q) = sum_i sum_x (q_{Kx}/|H|) sum_prefix weight(prefix|x,q) phi(C_i(prefix,x,q))-target(q). On interior q with positive support and C_i not at phi kinks, Rphi is C^1/C^2 rational-composed with smooth phi branch: dRphi/dq_r includes direct q derivatives of prefix weights/C_i and target, plus normalization terms constrained sum q=1; D^2 involves phi''*(dC)^2+phi'*d^2C and expectations over q-dependent X. No general convexity/concavity; Hessian indefinite possible.",
                     nonsmooth="phi(C) continuous but not C^1 at C=1 and branch kinks C=1/m. Near C=1 with delta=1-C, phi(C)=.5 delta ln(2e/delta)+O(delta) (numeric ratios ->1; see rows), so dphi/dC ~ -0.5 ln(2e/delta) -> -infinity: vertical tangent. If at q=delta0 a conditional is deterministic C_i=1 and perturbation q(t) introduces O(t) leakage, delta~c t, contribution phi(C_i(t))~.5 c t ln(2e/(c t)), positive one-sided slope +infinity and second derivative ~ -const/t -> -infinity. Symmetric FD of f(t)=t ln(1/t) at step h gives [f(2h)-2f(h)+f(0)]/h^2=-2ln2/h -> -infinity (numeric table); this is boundary singular curvature, not evidence of an interior dip. Interior q>0 with all C_i<1 bounded away from1 and kinks is smooth; at branch kinks derivative jumps (piecewise C^1) and finite-difference second derivatives depend on h; need branch-aware/Richardson/asymptotic checks. Rphi(q) can also be nonsmooth where hidden coordinate q_s hits0 (support transitions/deterministic conditionals).",
                     boundary_kkt="At q=delta0 vertex of Delta343, tangent cone directions v have v_s>=0 for s!=0 and v_0=-sum_{s!=0}v_s (feasible first-order); total simplex constraint means independent directions are e_g-e_0 (or e_g-delta0) with v_0 negative. One-sided directional derivative D Rphi[delta0;v]=sum_{g!=0}v_g A_g where A_g=partial_g Rphi-neutral - partial_0. Phase48: all342 single-coset rays from delta0 strictly increase Rphi (min C1 slope~8.96), i.e. all A_g>0; then delta0 is a strict first-order local minimum on the simplex (linear positive term dominates o(t) even if nonsmooth t ln terms positive). Negative second directional derivative along a ray does not refute local minimum: Rphi(t)=R0+A t+.5 B t^2+o(t^2) with A>0,B<0 rises initially, may bend; a dip below R0 requires enough negative curvature/nonlocal behavior and crossing; local min condition first-order positive is sufficient for small t. At interior q>0 KKT stationarity partial_s Rphi=lambda all s plus second-order condition on tangent: D^2 positive semidefinite on critical cone (zero first variation) is sufficient for strict local min; negative curvature along noncritical directions (nonzero gradient) doesn't imply local max/dip. No global convexity; local minima can be multiple; negative curvature at boundary/mixture means nonconvex, not contradiction.",
                     sparse="Sparse mixture q(t)=(1-sum_g t_g)delta0+sum_g t_g e_g, t_g>=0, sum t_g<=1: row weights linear in t: K_x(x+d)=[(1-sum t)1_{Kd=0}+sum_g t_g 1_{Kd=g? shifted syndrome}]W_d/Z0; new offset cosets enter linearly with t; p_x linear. First variation along t is linear in t_g (weights A_g) with possible +infinity t ln contributions when deterministic tail acquires leakage; cross second derivatives from shared prefixes/cosets (Hessian matrix in t) need not be diagonal; Hessian-vector/random directions at interior mixture capture interactions. Uniform q has Rphi6.659396 huge; Phase48 sparse/SLSQP candidates all >= vertex (none below), consistent with positive first slopes and vertex local min. Negative curvature could appear near delta0 due singular t ln tails or at interior mixtures where phi''/C nonlinear dominate; must be checked by exact Rphi line profiles; no proof interior dips absent or present; w1/w2/w4 evaluate.",
                     negative_curvature="What negative D^2 means: f''<0 along feasible v is local concavity of Rphi along that line, i.e. function can be above chord; it does not by itself lower the value below f(q) unless first derivative is negative or line search reaches a new basin. At a vertex with positive first derivative, negative curvature is compatible with local min and may indicate eventual turnover at finite t; at an interior point with gradient orthogonal/KKT, negative curvature on critical cone refutes local min (saddle/direction of descent if gradient zero along v); if gradient nonzero along v, descent is first-order determined by gradient not curvature. Negative curvature may be genuine (smooth interior) or an artifact/real singular of C->1 (diverging as1/h). Distinguish by h-refinement/Richardson, checking C_i states and phi branch, exact profile evaluation; no claim any negative curvature yields lower Rphi from theory; search w1/w2/w4.",
                     status="No derivative/Hessian numerical evaluation in this theory member (w1/w2/w4 compute all342 rays, Hessian-vector/random directions); no new lower Rphi/baseline update/negative claim; no invalid support-E L; no Theta(C7) claim; corridor unchanged."))
with open(OUT/"01_derivative_theory.json","w") as f:json.dump(out,f,indent=1)
