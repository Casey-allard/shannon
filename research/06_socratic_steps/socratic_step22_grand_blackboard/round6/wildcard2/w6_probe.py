import numpy as np, json, math
from scipy.optimize import minimize_scalar, differential_evolution

def A_cycle(n):
    A=np.zeros((n,n))
    for i in range(n):
        A[i,(i+1)%n]=1; A[i,(i-1)%n]=1
    return A

def theta_cycle(n):
    # Lovasz theta for odd cycle = n*cos(pi/n)/(1+cos(pi/n))
    return n*math.cos(math.pi/n)/(1+math.cos(math.pi/n))

def b17_from_eigs(lam, n):
    ab=np.abs(lam)
    return float(ab.sum()/n * np.sqrt(ab).sum())

out={}
for n in (5,7):
    A=A_cycle(n); ev=np.linalg.eigvalsh(A)
    cs=np.linspace(-3,3,120001)
    vals=np.array([b17_from_eigs(1+c*ev,n) for c in cs])
    i=int(np.argmin(vals))
    r=minimize_scalar(lambda c: b17_from_eigs(1+c*ev,n), bounds=(-3,3), method='bounded', options={'xatol':1e-13})
    # min rank over c
    rankvals=[]
    for c in cs[::40]:
        rankvals.append(int(np.sum(np.abs(1+c*ev)>1e-8)))
    out['C%d'%n]={'theta':float(theta_cycle(n)), 'b17_grid_min':float(vals[i]), 'b17_grid_arg':float(cs[i]), 'b17_local_min':float(r.fun), 'b17_local_arg':float(r.x), 'min_rank_over_c':int(min(rankvals))}

# general Hermitian fitting matrices: complex edge weights, DE (seeded)
def b17_general(x, n):
    F=np.eye(n,dtype=complex)
    for k in range(n):
        z=x[2*k]+1j*x[2*k+1]; i=k; j=(k+1)%n
        F[i,j]=z; F[j,i]=np.conj(z)
    lam,V=np.linalg.eigh(F); ab=np.abs(lam)
    diag_abs=(np.abs(V)**2)@ab
    return float(diag_abs.max()*np.sqrt(ab).sum())
for n in (5,7):
    res=differential_evolution(lambda x: b17_general(x,n), [(-2,2)]*(2*n), seed=1, maxiter=300, tol=1e-12, polish=True)
    out['C%d'%n]['b17_general_DE_min']=float(res.fun)
    out['C%d'%n]['b17_general_DE_x']=[float(v) for v in res.x]

# Meiburg Thm 11 arithmetic: Theta <= Theta_REV^{log|G|/(log|G|-log Theta_REV)}
ln7=math.log(7); th=theta_cycle(7); lnth=math.log(th); lnlo=math.log(3.2588407547461085)
exp_lo=ln7/(ln7-lnlo)
out['Meiburg_Thm11']={'theta7':th,'Theta_lo':3.2588407547461085,'ln7':ln7,'ln_theta':lnth,'ln_Theta_lo':lnlo,'exponent_at_Theta_lo':exp_lo,'Thm11_bound_if_ThetaREV=Theta_lo':math.exp(exp_lo*lnlo),'Thm11_bound_if_ThetaREV=theta':math.exp((ln7/(ln7-lnth))*lnth),'u_needed_for_bound_eq_theta':math.exp(lnth*ln7/(ln7+lnth))}

# G27 (complement of Schlafli) SRG (27,10,1,5): spectrum 10^1, 4^20? check: eigen of G27: k=10, r=1, s=-5 (mult 20,6)
# from SRG (27,10,1,5): eigenvalues 10, 1 (20), -5 (6)
ev27=np.array([10.0]*1+[1.0]*20+[-5.0]*6)
vals27=np.array([b17_from_eigs(1+c*ev27,27) for c in np.linspace(-1,1,40001)])
i27=int(np.argmin(vals27))
out['G27']={'theta':9.0,'b17_circulant_min':float(vals27[i27]),'arg':float(np.linspace(-1,1,40001)[i27])}

# W32.3 complement values
out['W323']={'theta_C7bar': 7/th, 'window_lo':7/th, 'sqrt5':math.sqrt(5)}

print(json.dumps(out, indent=1))
open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/wildcard2/w6_probe_results.json','w').write(json.dumps(out,indent=1))