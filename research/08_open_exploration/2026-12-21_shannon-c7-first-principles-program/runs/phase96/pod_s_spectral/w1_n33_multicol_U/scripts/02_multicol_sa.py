"""02_multicol_sa.py -- SA/ILS over general U4x21 F2 n12+n21->n33 objective; exact n12 coset spectrum formula."""
import json,math,os,random,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
spec=json.load(open(os.path.join(root,'phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'))); R12=np.array([z['Rphi_coset'] for z in spec['spectrum']],dtype=float)
d91=json.load(open(os.path.join(root,'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))); K21=np.array(d91['n21_current_D7721']['K_rows'],dtype=np.int64)
sp=importlib.util.spec_from_file_location('n21','n21_lib.py'); n21=importlib.util.module_from_spec(sp); sp.loader.exec_module(n21)
D21,wt21=n21.buildD(K21); D21=np.asarray(D21,dtype=np.int64); U1=1/(2*math.cos(math.pi/7)); w21=np.array([U1**int(x) for x in wt21]); p21=w21/float(w21.sum()); R21base=0.9468978101681351; old_avg=0.5573235087191935; old_Rphi=1.5042213188829896
def enc4(V):
 V=np.mod(V,7).astype(np.int64); return V[:,0]+7*V[:,1]+49*V[:,2]+343*V[:,3]
def avg_U(U):
 T=(-(D21@np.asarray(U,dtype=np.int64).T))%7; return float(p21@R12[enc4(T)])
def save(path,state):
 tmp=path+'.tmp'; json.dump(state,open(tmp,'w'),indent=1); os.replace(tmp,path)
def main():
 tag=os.environ.get('TAG','main'); rng=np.random.default_rng(20261296+sum(ord(c) for c in tag)); np.random.seed(20261296+sum(ord(c) for c in tag)); t0=time.time(); statefile=os.path.join(OUT,'02_state.json' if tag=='main' else f'02_state_{tag}.json')
 U0=np.zeros((4,21),dtype=np.int64); U0[:,10]=[0,0,0,2]
 archive=[{'U':U0.tolist(),'avg':old_avg,'Rphi':old_Rphi}]; best=archive[0]; history=[]; evals=0
 print('SEED',tag,best['avg'],best['Rphi'],flush=True); save(statefile,{'tag':tag,'evals':evals,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':False})
 for ch in range(80):
  if ch%5==0: U=U0.copy()
  elif ch%5==1: U=U0.copy(); U[:,int(rng.integers(21))]=rng.integers(0,7,size=4)
  elif ch%5==2: U=rng.integers(0,7,size=(4,21))
  elif ch%5==3 and archive: U=np.array(rng.choice(archive[:min(8,len(archive))])['U'],dtype=np.int64)
  else:
   U=U0.copy()
   for _ in range(rng.integers(2,6)):
    U[:,int(rng.integers(21))]=(U[:,int(rng.integers(21))] if False else U[:,int(rng.integers(21))])
   # random sparse perturbation
   for _ in range(rng.integers(1,6)): U[int(rng.integers(4)),int(rng.integers(21))]=int(rng.integers(7))
  cur=U.copy(); curv=avg_U(cur); evals+=1; T0=rng.choice([.0003,.0008,.0015,.003]); L=450
  for st in range(L):
   U2=cur.copy(); typ=rng.random()
   if typ<.28:
    i=int(rng.integers(4)); j=int(rng.integers(21)); U2[i,j]=(U2[i,j]+int(rng.integers(1,7)))%7
   elif typ<.42:
    for _ in range(2): i=int(rng.integers(4)); j=int(rng.integers(21)); U2[i,j]=(U2[i,j]+int(rng.integers(1,7)))%7
   elif typ<.58:
    j=int(rng.integers(21)); U2[:,j]=rng.integers(0,7,size=4)
   elif typ<.70:
    j,k=tuple(int(x) for x in rng.choice(21,size=2,replace=False)); a=int(rng.integers(1,7)); U2[:,j]=(U2[:,j]+a*U2[:,k])%7
   elif typ<.78:
    j,k=tuple(int(x) for x in rng.choice(21,size=2,replace=False)); U2[:,[j,k]]=U2[:,[k,j]]
   elif typ<.88:
    i,j=tuple(int(x) for x in rng.choice(4,size=2,replace=False)); a=int(rng.integers(1,7)); U2[i]=(U2[i]+a*U2[j])%7
   elif typ<.95 and archive:
    P=np.array(rng.choice(archive[:min(10,len(archive))])['U'],dtype=np.int64); j=int(rng.integers(21)); U2[:,j]=P[:,j]
   else:
    # structured row from D21 column pattern: set row to one existing D21 coordinate bits? random
    i=int(rng.integers(4)); j,k=tuple(int(x) for x in rng.choice(21,size=2,replace=False)); U2[i,j]=int(rng.integers(7)); U2[i,k]=int(rng.integers(7))
   v=avg_U(U2); evals+=1; temp=T0*(1-st/L)+1e-6
   if v<curv or rng.random()<math.exp(-(v-curv)/temp): cur=U2; curv=v
   if v<best['avg']-1e-12:
    best={'U':U2.tolist(),'avg':v,'Rphi':R21base+v}; history.append({'chain':ch,'step':st,'evals':evals,'seconds':round(time.time()-t0,2),**best}); print('*** IMPROVED ***',tag,ch,st,'avg',v,'Rphi',R21base+v,'sec',round(time.time()-t0,1),'U',U2.tolist(),flush=True); save(os.path.join(OUT,f'best_{tag}.json'),best)
   if v<archive[-1]['avg'] or len(archive)<20:
    archive.append({'U':U2.tolist(),'avg':v,'Rphi':R21base+v}); archive.sort(key=lambda a:a['avg']); 
    # dedup
    seen=set(); au=[]
    for a in archive:
     k=tuple(sum(a['U'],[]))
     if k in seen: continue
     seen.add(k); au.append(a)
     if len(au)>=20: break
    archive=au
   if (st+1)%150==0 or v<best['avg']-1e-12: save(statefile,{'tag':tag,'evals':evals,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':st,'seconds':round(time.time()-t0,2),'complete':False})
  if ch%10==0: print('CHAIN',tag,ch,'bestavg',best['avg'],'bestRphi',best['Rphi'],'evals',evals,'sec',round(time.time()-t0,1),flush=True)
  save(statefile,{'tag':tag,'evals':evals,'best':best,'archive_top20':archive,'history':history,'chain':ch,'step':L,'seconds':round(time.time()-t0,2),'complete':False})
 state={'tag':tag,'evals':evals,'best':best,'archive_top20':archive,'history':history,'seconds':round(time.time()-t0,2),'complete':True}; save(statefile,state); print('DONE',tag,best['avg'],best['Rphi'],'evals',evals,'sec',state['seconds'],flush=True)
if __name__=='__main__': main()
