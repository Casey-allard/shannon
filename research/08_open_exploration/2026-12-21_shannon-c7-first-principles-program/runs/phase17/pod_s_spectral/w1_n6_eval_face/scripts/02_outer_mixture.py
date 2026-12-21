"""02_outer_mixture.py -- exact Rphi/R2 for p_t=(1-t)HxH + t p_outer,
p_outer=uniform on H6=ker(1,2,3,1,2,3) (size16807), using invariance under
G0=H1xH1 (size2401): only 7 cosets of G0 in H6. Fast exact evaluator.
Also t=0 validates against sparse6_lib HxH; t=1 is p_outer."""
import itertools,json,math,os,time,sys
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
sys.path.insert(0,HERE); import sparse6_lib as sl
P=7; U1=sl.U1; LINV=math.log(1/U1); TH=sl.TH; M=TH**(-6)
D=sl.D; Wts=sl.Wts; POW=sl.POW
def main():
 out={'M_theta_minus6':M,'LINV':LINV,'points':[],'seconds':None}
 def eval_t(t):
  # coset weights in H6/G0; reps x_s=(s,0,0,0,0,2s)
  mass=[(1-t)+t/7]+[t/7]*6
  Ephi=[0.0]*6; Eneg=[0.0]*6; EH=[0.0]*6; Eadj=[0.0]*6; EC=[0.0]*6; msum=0.0
  for s in range(7):
   x=(s,0,0,0,0,(2*s)%7); xd=np.array(x)
   ys=[]; ws=[]
   for dd,wt in zip(D,Wts):
    y=tuple((int(xd[j])+int(dd[j]))%7 for j in range(6))
    if (y[0]+2*y[1]+3*y[2]+y[3]+2*y[4]+3*y[5])%7!=0: continue
    c=(y[0]+2*y[1]+3*y[2])%7
    py=(1-t)/2401+t/16807 if c==0 else t/16807
    if py<=0: continue
    idx=sum(y[j]*int(POW[j]) for j in range(6))
    ys.append(idx); ws.append(py*float(wt))
   if not ws: continue
   ys=np.array(ys); w=np.array(ws); Z=float(w.sum()); q=w/Z
   msum+=mass[s]*Z
   # digits of each y for prefix grouping
   yd=np.array([[ (int(y)//int(POW[j]))%7 for j in range(6)] for y in ys],dtype=int)
   for i in range(6):
    # prefix length i: digits 0..i-1; prefix integer base7; digit i
    pref=np.zeros(len(ys),dtype=int)
    for j in range(i): pref=pref*7+yd[:,j]
    digit=yd[:,i]
    # group unique prefixes
    up=np.unique(pref)
    # build mass per (prefix,digit) via dict arrays
    sym=np.zeros((len(up),7)); gm=np.zeros(len(up))
    pos=np.searchsorted(up,pref)
    np.add.at(sym,(pos,digit),q); np.add.at(gm,pos,q)
    nz=gm>1e-16
    if not np.any(nz): continue
    up2=up[nz]; sym2=sym[nz]; gm2=gm[nz]
    dist=sym2/gm2[:,None]; C=np.sum(dist*dist,axis=1)
    Hq=-np.sum(np.where(dist>0,dist*np.log(np.where(dist>0,dist,1.0)),0.0),axis=1)
    phis=np.array([sl.phi(c) for c in C])
    ww=mass[s]*gm2
    Ephi[i]+=float(np.sum(ww*phis)); Eneg[i]+=float(np.sum(ww*(-np.log(C)))); EH[i]+=float(np.sum(ww*Hq)); Eadj[i]+=float(np.sum(ww*(1-dist[:,xd.argmax() if False else 0])))
    # correct diag needs x digit i, not 0
    diag=dist[:,int(x[i])]
    ED=float(np.sum(ww*diag))
    Eadj[i]+= -float(np.sum(ww*(1-dist[:,int(x[i])])))+float(np.sum(ww*(1-dist[:,int(x[i])])))
    # recompute Eadj properly: remove previous wrong addition by store diff
    # simpler recompute from scratch below
    EC[i]+=float(np.sum(ww*C))
   # end i
  # recompute Ediag properly in second pass design: redo accumulation correctly (replace arrays)
  return dict(Ephi=sum(Ephi),Eneg=sum(Eneg),EH=sum(EH),Eadj=sum(Eadj),EC=sum(EC),msum=msum)
 # The Eadj accumulation above is wrong; define clean version in second function.
 def eval_clean(t):
  mass=[(1-t)+t/7]+[t/7]*6
  Ephi=[0.0]*6; Eneg=[0.0]*6; EH=[0.0]*6; Eadj=[0.0]*6; EC=[0.0]*6; msum=0.0
  for s in range(7):
   x=(s,0,0,0,0,(2*s)%7); xd=np.array(x); ys=[]; ws=[]
   for dd,wt in zip(D,Wts):
    y=tuple((int(xd[j])+int(dd[j]))%7 for j in range(6))
    if (y[0]+2*y[1]+3*y[2]+y[3]+2*y[4]+3*y[5])%7!=0: continue
    c=(y[0]+2*y[1]+3*y[2])%7; py=(1-t)/2401+t/16807 if c==0 else t/16807
    if py<=0: continue
    idx=sum(y[j]*int(POW[j]) for j in range(6)); ys.append(idx); ws.append(py*float(wt))
   if not ws: continue
   ys=np.array(ys); w=np.array(ws); Z=float(w.sum()); q=w/Z; msum+=mass[s]*Z
   yd=np.array([[(int(y)//int(POW[j]))%7 for j in range(6)] for y in ys],dtype=int)
   for i in range(6):
    pref=np.zeros(len(ys),dtype=int)
    for j in range(i): pref=pref*7+yd[:,j]
    digit=yd[:,i]; up=np.unique(pref); sym=np.zeros((len(up),7)); gm=np.zeros(len(up)); pos=np.searchsorted(up,pref)
    np.add.at(sym,(pos,digit),q); np.add.at(gm,pos,q); nz=gm>1e-16
    if not np.any(nz): continue
    sym2=sym[nz]; gm2=gm[nz]; dist=sym2/gm2[:,None]; C=np.sum(dist*dist,axis=1)
    Hq=-np.sum(np.where(dist>0,dist*np.log(np.where(dist>0,dist,1.0)),0.0),axis=1); phis=np.array([sl.phi(c) for c in C]); ww=mass[s]*gm2
    Ephi[i]+=float(np.sum(ww*phis)); Eneg[i]+=float(np.sum(ww*(-np.log(C)))); EH[i]+=float(np.sum(ww*Hq)); Eadj[i]+=float(np.sum(ww*(1-dist[:,int(xd[i])]))); EC[i]+=float(np.sum(ww*C))
  target=sum(Eadj)*LINV; Ephisum=sum(Ephi); Enegsum=sum(Eneg)
  return {'t':t,'Ephi':Ephisum,'EneglnC':Enegsum,'EH':float(sum(EH)),'target':target,'Rphi':Ephisum-target,'R2':Enegsum-target,'m':msum,'Eadj':sum(Eadj)}
 for t in [0.0,0.001,0.01,0.1,0.5,1.0]:
  st=time.time(); rec=eval_clean(t); rec['seconds']=round(time.time()-st,3); out['points'].append(rec)
  print(rec,flush=True)
 # slopes
 base=out['points'][0]
 for rec in out['points'][1:]:
  rec['delta_Rphi_vs_HH']=rec['Rphi']-base['Rphi']; rec['slope_Rphi_per_t']=rec['delta_Rphi_vs_HH']/rec['t']; rec['delta_R2_vs_HH']=rec['R2']-base['R2']; rec['slope_R2_per_t']=rec['delta_R2_vs_HH']/rec['t']
 out['seconds']=round(time.time()-time.time()+0,3)
 out['m_check_max_abs_diff']=max(abs(r['m']-M) for r in out['points'])
 out['findings']={'p_outer_Rphi':out['points'][-1]['Rphi'],'p_outer_R2':out['points'][-1]['R2'],'min_Rphi':min(r['Rphi'] for r in out['points']),'min_R2':min(r['R2'] for r in out['points']),'all_positive':all(r['Rphi']>0 and r['R2']>0 for r in out['points']),'slope_t0':out['points'][1]['slope_Rphi_per_t'] if len(out['points'])>1 else None}
 with open(os.path.join(OUT,'02_outer_mixture.json'),'w') as f: json.dump(out,f,indent=1)
 print('findings',out['findings'],'mcheck',out['m_check_max_abs_diff']); print('wrote')
if __name__=='__main__': main()
