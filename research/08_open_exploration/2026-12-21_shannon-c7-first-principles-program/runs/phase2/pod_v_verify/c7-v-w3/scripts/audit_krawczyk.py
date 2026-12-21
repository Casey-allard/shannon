#!/usr/bin/env python3
"""Audit w3's Krawczyk certificate for O34_allones.

Checks: (1) whether the reported PASS covers all 64 equations of (AxBxC)T=D4 or
only a selected 36x36 subsystem; (2) rank of the symmetric-ansatz Jacobian;
(3) full residual at the numeric symmetric solution and at the rational center x0;
(4) residual of the unselected equations after solving the selected square
subsystem numerically (does the square solution solve the full system?).
Uses w3's own read-only helper functions for reconstruction.
"""
import sys, os, json, numpy as np
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
W3=os.path.join(ROOT,'runs','phase2','pod_t_tensor','agents','c7-t-w3')
sys.path.insert(0,os.path.join(W3,'scripts'))
import p2_o34_probe as PR
import p2_krawczyk as KR
import w3p2_lib as L
OUT={}
for fam in ['357','367','567']:
    T=PR.build_O34(fam); swap=KR.SWAPS[fam]
    Tn=np.asarray(L.T_to_numpy(T))
    val,xstar=PR.find_sym_numeric(T,swap=swap,restarts=8,seed=17,max_nfev=400)
    xstar=np.asarray(xstar,float)
    full=KR.phi_numeric(xstar,swap,Tn)
    target=np.zeros((4,4,4)); 
    for i in range(4): target[i,i,i]=1.0
    res_full=float(np.max(np.abs(full-target)))
    # Jacobian rank of symmetric ansatz at xstar
    Jsym=KR.jac_sym_numeric(xstar,swap,Tn)
    s=np.linalg.svd(Jsym,compute_uv=False)
    rk=int((s>1e-8*max(1.0,s[0])).sum())
    # replicate w3 selection to get x0
    Jfull=KR.jac_sym_numeric(xstar,swap,Tn)
    A=Jfull.copy(); rowperm=list(range(64)); colperm=list(range(56)); piv=[]
    for k in range(36):
        sub=np.abs(A[k:,k:]); i,j=np.unravel_index(np.argmax(sub),sub.shape); i+=k; j+=k
        A[[k,i]]=A[[i,k]]; rowperm[k],rowperm[i]=rowperm[i],rowperm[k]
        A[:,[k,j]]=A[:,[j,k]]; colperm[k],colperm[j]=colperm[j],colperm[k]
        if abs(A[k,k])<1e-12: break
        piv.append(abs(A[k,k])); A[k,:]/=A[k,k]
        for r in range(k+1,64): A[r,:]-=A[r,k]*A[k,:]
    rows=rowperm[:36]; free=sorted(colperm[:36]); fixed=sorted(colperm[36:])
    D=10**6
    x0=np.array([round(float(v)*D)/D for v in xstar],float)
    Phi_x0=KR.phi_numeric(x0,swap,Tn)
    res_x0_full=float(np.max(np.abs(Phi_x0-target)))
    res_x0_sel=float(np.max(np.abs((Phi_x0-target).reshape(-1)[rows])))
    # Newton solve selected 36x36 subsystem with fixed vars held at x0, starting from xstar's free coords
    def Fsel(xfree):
        x=np.array(x0,float); x[free]=xfree
        Phi=KR.phi_numeric(x,swap,Tn)
        return (Phi-target).reshape(-1)[rows]
    xf=xstar[free].copy()
    ok_newton=True
    for it in range(30):
        f=Fsel(xf)
        if np.max(np.abs(f))<1e-14: break
        x=np.array(x0,float); x[free]=xf
        J=np.array(KR.jac_sym_numeric(x,swap,Tn))[:,free]
        # solve least squares J dx = -f (36x36)
        try: dx=np.linalg.solve(J,-f)
        except np.linalg.LinAlgError:
            ok_newton=False; break
        xf=xf+dx
    fsel=Fsel(xf)
    x_sol=np.array(x0,float); x_sol[free]=xf
    Phi_sol=KR.phi_numeric(x_sol,swap,Tn)
    diff=np.abs(Phi_sol-target).reshape(-1)
    res_sol_sel=float(np.max(diff[rows]))
    unsel=[r for r in range(64) if r not in rows]
    res_sol_unsel=float(np.max(diff[unsel])) if unsel else 0.0
    OUT[fam]={'numeric_sym_residual_reported':float(val),
              'full_residual_at_xstar':res_full,
              'Jsym_numerical_rank':rk,'n_singular_values':len(s),
              'n_selected_equations':len(rows),'n_unselected_equations':len(unsel),
              'x0_full_residual':res_x0_full,'x0_selected_residual':res_x0_sel,
              'square_subsystem_newton_sel_residual':res_sol_sel,
              'square_subsystem_unselected_residual_max':res_sol_unsel,
              'full_system_solved_by_square_solution':res_sol_unsel<1e-10}
    print('===',fam,OUT[fam],flush=True)
json.dump(OUT,open(os.path.join(HERE,'..','outputs','audit_krawczyk.json'),'w'),indent=1)
