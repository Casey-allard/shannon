"""Validate R_J/R_full on known P3 points; hierarchy checks."""
import json,math,os,sys,itertools
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import jfull_lib as jf
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'; CRP=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
def main():
 u=jf.U1; den=5-u-u*u; a=1/den; b=(1-u)/den; c=(1+u-u*u)/den; p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]
 with open(os.path.join(CRP,'runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json')) as f: rows=json.load(f)
 p2=np.array([r['p'] for r in rows if abs(r['s']-u)<1e-12][0],float); p2/=p2.sum()
 Hidx=[x0*49+x1*7+x2 for x0 in range(7) for x1 in range(7) for x2 in range(7) if (x0+2*x1+3*x2)%7==0]
 pH=np.zeros(343); pH[Hidx]=1/49
 pts={'H':pH,'p1^3':np.kron(np.kron(p1,p1),p1),'p1xp2':np.kron(p1,p2),'uniform':np.ones(343)/343}
 out={'points':{}}
 for nm,p in pts.items():
  r=jf.jfull(p,need_grad=False); out['points'][nm]={'R_J':r['R_J'],'R_full':r['R_full'],'ECs':r['ECs'],'C_full':r['C_full'],'target':r['target']}; print(nm,r['R_J'],r['R_full'],'ECs',r['ECs'],'Cfull',r['C_full'])
 with open(os.path.join(OUT,'01_validate_known.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
