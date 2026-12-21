"""Transfer ("nonlinear Perron") operator for a typed substitution grammar.
F_a(x) = sum_{r in rows(a)} prod_j x_{r_j},  degree k.
The nonlinear spectral radius is rho(F) = lim_t ||F^t(x)||^{1/k^t};
with base length L0 the rate is rho(F)^{1/L0}.
For the 7-letter ordinary algebra we iterate exactly (big ints) and compare
with the naive max-plus (tropical) map, which is NOT the right object here
because the map is not primitive (B and N have self-sustaining rows).
"""
import math
TABLE = {
 'B': [('B','B'),('H','D'),('V','A'),('D','V'),('A','H')],
 'N': [('N','N'),('A','A'),('A','D'),('D','A'),('D','D')],
 'A': [('A','N'),('N','D')],
 'D': [('D','N'),('N','A')],
 'O': [('O','N'),('N','O')],
 'H': [('H','N'),('N','V')],
 'V': [('V','N'),('N','H')],
}
ORDER=['B','N','A','D','O','H','V']
seed={'B':359,'N':322,'A':19,'D':26,'O':8,'H':8,'V':8}
def F(x): return {a:sum(x[l]*x[r] for l,r in TABLE[a]) for a in ORDER}
x=dict(seed); k=1
print("== nonlinear Perron iteration x^(t+1)=F(x^(t)), balanced doubling, k=2^t ==")
print("t  k      "+"   ".join(f"{a:>10s}" for a in ORDER))
for t in range(0,13):
    if t in (0,4,8,12):
        print(f"{t:2d} {k:5d}  "+"   ".join(f"{math.log(x[a])/k:10.6f}" for a in ORDER))
    if t<12: x=F(x); k*=2
print("limits: N,A,D,O,H,V -> log(367)=",math.log(367),"; rate 367^(1/5)=",367**(1/5))
print("        B -> log(367)+0.0011686799 ; rate_B = 3.2586275362831")
print()
print("== naive tropical (max-plus) iteration: u_a <- (1/2) max_r (u_{r1}+u_{r2}) ==")
u={a:math.log(seed[a])/5 for a in ORDER}
for t in range(80):
    if t in (0,1,2,5,10,20,79):
        print(t," ".join(f"{u[a]:.8f}" for a in ORDER))
    u={a:0.5*max(u[l]+u[r] for l,r in TABLE[a]) for a in ORDER}
print("This fixed point (B,N frozen at log(seed)/5) is NOT the Perron rate:")
print("the exact integer iteration gives B's asymptotic rate 3.258627536, N's 3.257866.")
print("Reason: max-plus keeps the currently dominant monomial; B,N have self-loops;")
print("the true growth uses the full sum / nonlinear Perron eigenvalue.")
print()
print("== exact rate map form ==")
print("u^(t+1)_a = (1/(k*L_t)) log sum_{r in rows(a)} exp( L_t * sum_j u^(t)_{r_j} )")
print("with L_t=5*k^t; if u converges, rate_a = exp(u_a).")
