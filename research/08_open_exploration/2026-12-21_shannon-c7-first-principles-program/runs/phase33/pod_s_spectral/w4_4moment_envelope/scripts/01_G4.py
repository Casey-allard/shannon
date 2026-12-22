#!/usr/bin/env python3
"""Phase 33 / w4: 4-moment (and 5-moment) lower envelopes for Y=-ln C on [0,ln3]."""
import json,math,pathlib
import numpy as np
from scipy.optimize import linprog
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_G4.json'
L=math.log(3);U1=1/(2*math.cos(math.pi/7));LN1U=math.log(1/U1)
# baseline atom specs from assignment: level index: list of (C,prob)
atoms={0:[(.650216817,1.0)],1:[(.847369,.792959),(.714206,.207041)],
 2:[(.530629,.171278),(.576242,.728516),(1.0,.100206)],
 3:[(.780327,.299345),(.795573,.164649),(.847322,.536006)],
 4:[(1.0,1.0)],
 5:[(.639961,.145621),(.719232,.754173),(1.0,.100206)],
 6:[(1.0,1.0)],7:[(1.0,1.0)],8:[(1.0,1.0)]}
# fix ordering/prob normalized; assignment probs sum? check
for i,arr in atoms.items():
 s=sum(p for c,p in arr)
 if abs(s-1)>1e-5: print('warn probs sum',i,s)
 #print(i,[(-math.log(c),p) for c,p in arr])

def envelope_moment(probs,Ys,degree,ngrid=400):
    # moments in t=Y/L, raw powers 0..degree
    ts=np.array(Ys)/L
    m=np.array([sum(p*(t**k) for p,t in zip(probs,ts)) for k in range(degree+1)])
    # adaptive dual: q polynomial degree<=degree <= e^{-L t} on grid
    grid=np.unique(np.concatenate([np.linspace(0,1,ngrid),np.array(Ys)/L]))
    for it in range(40):
        V=np.column_stack([grid**k for k in range(degree+1)])
        f=np.exp(-L*grid)
        res=linprog(-m,A_ub=V,b_ub=f,bounds=[(None,None)]*(degree+1),method='highs')
        coef=res.x
        # evaluate violation on dense grid + derivative-critical refinement
        tf=np.linspace(0,1,20001)
        Q=sum(coef[k]*tf**k for k in range(degree+1));F=np.exp(-L*tf);viol=Q-F
        j=np.argmax(viol);mv=viol[j]
        if mv<=1e-12:break
        # add top violating points + around
        idx=np.where(viol>1e-12)[0]
        add=tf[idx]
        # keep max 200 points
        if len(add)>200:
            # cluster take evenly
            add=add[np.linspace(0,len(add)-1,200).astype(int)]
            add=np.unique(np.concatenate([add,[tf[j]]]))
        grid=np.unique(np.concatenate([grid,add]))
    # final fine violation
    tf=np.linspace(0,1,100001);Q=sum(coef[k]*tf**k for k in range(degree+1));viol=Q-np.exp(-L*tf)
    D=float(np.dot(coef,m))
    return {'degree':degree,'moments_t':m.tolist(),'Y_moments':[float(m[k]*(L**k)) for k in range(degree+1)],
            'dual_coef_t':coef.tolist(),'dual_obj':D,'dual_obj_log':math.log(D) if D>0 else None,
            'max_violation_dense':float(viol.max()),'grid_size':len(grid),'iters':it+1,'status':res.status}

def G_for_level(i,degree=4):
    arr=atoms[i];probs=[p for c,p in arr];Ys=[-math.log(c) for c,p in arr]
    mu=sum(p*y for p,y in zip(probs,Ys));mvar=sum(p*(y-mu)**2 for p,y in zip(probs,Ys))
    Mact=sum(p*c for c,p in arr)
    if max(Ys)-min(Ys)<1e-14:
        return {'level':i,'probs':probs,'atoms_Y':Ys,'mu':mu,'var':mvar,'g_actual':0.0,'G':0.0,'gap_g_minus_G':0.0,'M_actual':Mact,'M_min':Mact,'env':{'degree':degree,'dual_coef_t':None,'dual_obj':Mact,'dual_obj_log':-mu,'max_violation_dense':0.0,'status':0}}
    env=envelope_moment(probs,Ys,degree)
    # actual E[e^{-Y}]=E C
    Mact=sum(p*c for c,p in arr);gactual=mu+math.log(Mact)
    G=mu+env['dual_obj_log']
    return {'level':i,'probs':probs,'atoms_Y':Ys,'mu':mu,'var':mvar,'g_actual':gactual,'G':G,'gap_g_minus_G':gactual-G,
            'M_actual':Mact,'M_min':env['dual_obj'],'env':env}

def main():
    out={'L':L,'levels_G4':[],'levels_G5':[],'atoms':{str(k):[[c,p] for c,p in v] for k,v in atoms.items()}}
    for deg in (4,5):
        rows=[];totG=0;totg=0
        for i in range(9):
            r=G_for_level(i,deg);rows.append(r);totG+=r['G'];totg+=r['g_actual']
        out['levels_G%d'%deg]=rows
        out['sum_G%d'%deg]=totG;out['sum_g']=totg
        print('degree',deg,'sumG',totG,'actual',totg,'diff',totg-totG)
        for r in rows:
            if r['g_actual']>1e-12 or abs(r['G'])>1e-12:print(' ',r['level'],'mu %.6f g %.9f G %.9f diff %.3e Mact %.9f Mmin %.9f viol %.2e'%(r['mu'],r['g_actual'],r['G'],r['gap_g_minus_G'],r['M_actual'],r['M_min'],r['env']['max_violation_dense']))
    # baseline constants
    RJ=-0.020822570099733;R2=0.006290758767102833;gap=0.027113328867
    G3_assign=0.027085087272
    out['comparison']={'RJ':RJ,'R2':R2,'actual_gap':gap,'G3_assigned':G3_assign,'R_J_plus_G3':RJ+G3_assign,
      'sum_G4':out['sum_G4'],'RJ_plus_G4':RJ+out['sum_G4'],'sum_g_minus_G4':gap-out['sum_G4'],
      'sum_G5':out['sum_G5'],'RJ_plus_G5':RJ+out['sum_G5'],'sum_g_minus_G5':gap-out['sum_G5'],
      'c0_assign':0.000698973196}
    OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out['comparison'],indent=2));print('wrote',OUT)
if __name__=='__main__':main()
