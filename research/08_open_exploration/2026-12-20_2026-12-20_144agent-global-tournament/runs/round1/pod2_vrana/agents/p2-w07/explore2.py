#!/usr/bin/env python3
import sys, json, math
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'shared'))
import graphlib as gl

G = gl.gate_graphs()
ALPHA = {"Kbar_2":2,"Kbar_3":3,"Kbar_4":4,"C5":2,"C7":3,"Cbar7":2,"C5_sq":5,"C7_sq":10,"C7_x_Cbar7":7}
SQRT5 = math.sqrt(5.0)
V7 = 7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
V7C = 7.0/V7
TOL = 1e-8

def ev(A):
    return np.linalg.eigvalsh(A.astype(float))

def counts(e):
    npos=int(np.sum(e>TOL)); nneg=int(np.sum(e<-TOL)); n0=len(e)-npos-nneg
    return npos,nneg,n0

def mults(e):
    # cluster eigenvals within tol, return sorted list of (value, mult)
    out=[]
    for v in sorted(e):
        if out and abs(v-out[-1][0])<1e-7:
            out[-1][1]+=1; out[-1][0]=(out[-1][0]*(out[-1][1]-1)+v)/out[-1][1]
        else:
            out.append([v,1])
    return [(float(v),m) for v,m in out]

def hoffman_from_ev(e,n):
    d=float(e[-1]); lmin=float(e[0])
    if abs(d-lmin)<1e-12:
        return float(n)  # edgeless graph convention: alpha=n
    return n*(-lmin)/(d-lmin)

def inertia_from_ev(e):
    npos,nneg,n0=counts(e)
    return float(n0+min(npos,nneg))

def comp_ev(A):
    return ev(gl.complement(A))

def estrada(e):
    return float(np.sum(np.exp(e)))

# functional catalogue: name -> (fn(evG, evComp, n), description)
F = {}
def add(name, fn, desc, valid_general=True, regular_only=False):
    F[name]=(fn,desc,valid_general,regular_only)

add("hoffman", lambda e,ec,n: hoffman_from_ev(e,n), "Hoffman ratio n(-lmin)/(lmax-lmin) on A(G); edgeless -> n", regular_only=True)
add("hoffman_complement", lambda e,ec,n: hoffman_from_ev(ec,n), "Hoffman ratio on complement Gbar", regular_only=True)
add("inertia", lambda e,ec,n: inertia_from_ev(e), "Cvetkovic inertia n0+min(n+,n-) of A(G)")
add("inertia_complement", lambda e,ec,n: inertia_from_ev(ec), "Cvetkovic inertia of A(Gbar)")
for c in (0.25,0.5,1.0,1.5,2.0,-0.5,-1.0):
    add(f"inertia_shift_{c:g}", (lambda c: lambda e,ec,n: inertia_from_ev(e+c))(c), f"Cvetkovic inertia of A(G)+{c:g}*I")
add("inertia_Q", lambda e,ec,n: inertia_from_ev(e+float(e[-1])), "inertia of signless Laplacian Q=D+A (d+lambdas)")
add("inertia_L", lambda e,ec,n: inertia_from_ev(float(e[-1])-e), "inertia of Laplacian L=D-A (d-lambdas)")
add("inertia_A_plus_J", lambda e,ec,n: inertia_from_ev(np.concatenate(([e[-1]+n],e[1:]))), "inertia of A+J (regular)")
add("inertia_seidel", lambda e,ec,n: inertia_from_ev(np.concatenate(([n-1-2*e[-1]],-1-2*e[1:]))), "inertia of Seidel matrix J-I-2A (regular)")
add("energy", lambda e,ec,n: float(np.sum(np.abs(e))), "graph energy sum|lambdas|")
add("energy_n_minus_half", lambda e,ec,n: n-0.5*float(np.sum(np.abs(e))), "n - E/2")
add("energy_half_n_plus", lambda e,ec,n: 0.5*(n+float(np.sum(np.abs(e)))), "(n+E)/2")
add("energy_half", lambda e,ec,n: 0.5*float(np.sum(np.abs(e))), "E/2")
add("energy_over_n", lambda e,ec,n: float(np.sum(np.abs(e)))/n, "E/n")
add("estrada", lambda e,ec,n: estrada(e), "Estrada index sum exp(lambda)")
add("log_estrada", lambda e,ec,n: math.log(estrada(e)), "log Estrada index")
add("estrada_minus_n_plus_1", lambda e,ec,n: estrada(e)-n+1, "EE-n+1")
add("estrada_over_n", lambda e,ec,n: estrada(e)/n, "EE/n")
add("spectral_radius", lambda e,ec,n: float(e[-1]), "spectral radius lambda_max")
add("n_minus_rho", lambda e,ec,n: n-float(e[-1]), "n - rho(G) (regular)")
add("n_minus_rho_comp", lambda e,ec,n: n-float(ec[-1]), "n - rho(Gbar) = d+1 (regular)")
add("degree_plus_one", lambda e,ec,n: float(e[-1])+1.0, "d+1 = lambda_max+1")
add("mult_all", lambda e,ec,n: n-max(m for _,m in mults(e)), "n - max eigenvalue multiplicity (incl. zero)")
def _mult_nonzero(e,ec,n):
    ms=[m for v,m in mults(e) if abs(v)>1e-7]
    return float(n-max(ms)) if ms else float(n)
add("mult_nonzero", _mult_nonzero, "n - max nonzero eigenvalue multiplicity")
add("mult_lmax", lambda e,ec,n: n-mults(e)[-1][1], "n - multiplicity of lambda_max")
add("mult_lmin", lambda e,ec,n: n-mults(e)[0][1], "n - multiplicity of lambda_min")
add("npos_plus_n0", lambda e,ec,n: float(counts(e)[0]+counts(e)[2]), "n_+ + n_0 (one-sided inertia)")
add("nneg_plus_n0", lambda e,ec,n: float(counts(e)[1]+counts(e)[2]), "n_- + n_0 (one-sided inertia)")
add("npos", lambda e,ec,n: float(counts(e)[0]), "number of positive eigenvalues")
add("nneg", lambda e,ec,n: float(counts(e)[1]), "n_+ + n_0? no: number of negative eigenvalues")
add("rank", lambda e,ec,n: float(n-counts(e)[2]), "rank(A)")
add("n0", lambda e,ec,n: float(counts(e)[2]), "nullity of A")
# mixed / asymmetric modifications
add("max_hoffman_inertia", lambda e,ec,n: max(hoffman_from_ev(e,n), inertia_from_ev(e)), "max(H(G), I(G))")
add("min_hoffman_inertia", lambda e,ec,n: min(hoffman_from_ev(e,n), inertia_from_ev(e)), "min(H(G), I(G))")
add("max_hoffmanC_inertia", lambda e,ec,n: max(hoffman_from_ev(ec,n), inertia_from_ev(e)), "max(H(Gbar), I(G))")
add("avg_hoffman_comp", lambda e,ec,n: 0.5*(hoffman_from_ev(e,n)+hoffman_from_ev(ec,n)), "(H(G)+H(Gbar))/2")
add("geom_hoffman_comp", lambda e,ec,n: math.sqrt(max(0.0,hoffman_from_ev(e,n)*hoffman_from_ev(ec,n))), "sqrt(H(G)H(Gbar))")
add("min_hoffman_both", lambda e,ec,n: min(hoffman_from_ev(e,n),hoffman_from_ev(ec,n)), "min(H(G),H(Gbar))")
add("max_hoffman_both", lambda e,ec,n: max(hoffman_from_ev(e,n),hoffman_from_ev(ec,n)), "max(H(G),H(Gbar))")
def pooled(e,ec,n):
    lo=min(float(e[0]),float(ec[0])); hi=max(float(e[-1]),float(ec[-1]))
    if hi-lo<1e-12: return float(n)
    return 2.0*n*(-lo)/(hi-lo)
add("pooled_spectral_ratio", pooled, "Hoffman ratio on pooled spectra of G and Gbar (2n(-min lmin)/(max lmax-min lmin))")
def quad_rank(e,ec,n):
    ms=sorted([m for v,m in mults(e) if abs(v)>1e-7],reverse=True)
    return float(n-(ms[0]+ms[1])) if len(ms)>=2 else float(n-ms[0]) if ms else float(n)
add("quad_rank_parabola", quad_rank, "n - (sum of two largest nonzero eigenvalue multiplicities): quadratic-polynomial rank bound (spectral parabola)")
def poly_rank_deg3(e,ec,n):
    ms=sorted([m for v,m in mults(e) if abs(v)>1e-7],reverse=True)
    return float(n-sum(ms[:3]))
add("cubic_rank_parabola", poly_rank_deg3, "n - (sum of three largest nonzero eigenvalue multiplicities)")

rows={}
for name,(fn,desc,vg,ro) in F.items():
    vals={}; evs={}
    for k,A in G.items():
        e=ev(A); ec=comp_ev(A)
        evs[k]=(e,ec)
        vals[k]=float(fn(e,ec,A.shape[0]))
    rows[name]={"values":vals}
    # validity on known alpha
    inval=[k for k in G if vals[k] < ALPHA[k]-1e-9]
    # submultiplicativity
    sub=[]
    for lhs,a,b in (("C5_sq","C5","C5"),("C7_sq","C7","C7"),("C7_x_Cbar7","C7","Cbar7")):
        excess=vals[lhs]-vals[a]*vals[b]
        sub.append((lhs,excess,excess<=1e-9))
    g2=vals["C5"]>=SQRT5-1e-12
    g3a=vals["C7"]<V7
    g3b=vals["Cbar7"]>V7C
    dual=vals["C7"]*vals["Cbar7"]>=7.0-1e-9
    rows[name].update({"inval":inval,"sub":sub,"g2":g2,"g3a":g3a,"g3b":g3b,"dual":dual,
        "all_ok": (not inval) and all(x[2] for x in sub) and g2 and g3a and g3b and dual})

print("%-26s %7s %7s %7s %7s %7s %7s | inval sub g2 g3a g3b dual ALL"%("name","Kbar2","C5","C7","Cbar7","C5sq","C7sq"))
for name in F:
    v=rows[name]["values"]; r=rows[name]
    print("%-26s %7.3f %7.3f %7.3f %7.3f %7.3f %7.3f | %-10s %-3s %-2s %-3s %-3s %-4s %s"%(
        name,v["Kbar_2"],v["C5"],v["C7"],v["Cbar7"],v["C5_sq"],v["C7_sq"],
        ",".join(k for k in r["inval"]) or "-",
        "OK" if all(x[2] for x in r["sub"]) else "FAIL",
        "OK" if r["g2"] else "FAIL","OK" if r["g3a"] else "FAIL","OK" if r["g3b"] else "FAIL",
        "OK" if r["dual"] else "FAIL","OK" if r["all_ok"] else "FAIL"))
print()
print("V7=%.16f V7C=%.16f sqrt5=%.16f"%(V7,V7C,SQRT5))
print("Special values:")
for name in ["hoffman","hoffman_complement","inertia","energy","estrada","spectral_radius","n_minus_rho","max_hoffmanC_inertia","pooled_spectral_ratio","quad_rank_parabola","npos_plus_n0"]:
    print(name, rows[name]["values"])
