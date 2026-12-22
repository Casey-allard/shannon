"""02_order_scan.py -- sampled block-interleaving/random/swap-probe order scans
for lowest n21 7D direct sums."""
import importlib.util,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(HERE,'01_n21_products.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib); U1=lib.U1
def main():
 t0=time.time(); D9b=lib.getD(lib.n9best); D6best=lib.getD(lib.n6best); D6kso=lib.getD(lib.kstar_orig); L3=lib.getD(lib.L3row.reshape(1,3)); D6b15=lib.getD(np.array([[2,5,5,1,0,4],[4,1,5,5,6,1]],dtype=int)); D15=lib.cart([D6b15,D9b]); D12perm=lib.cart([D6kso,D6kso])[:,lib.n12order]
 scans={'AB_n9bestR2_x2_plus_line':(lib.cart([D9b,D9b,L3]),[9,9,3],6,6,2,4),'C_n12bestR2_plus_n9bestR2':(lib.cart([D12perm,D9b]),[12,9],6,6,2,4),'D_n15best_plus_n6bestR2':(lib.cart([D15,D6best]),[15,6],6,6,2,4)}
 out={'scans':{},'note':'sampled block-preserving interleavings + random full perms + random swap probes; not exhaustive 21!.'}
 for name,(D,blocks,nint,nrand,stages,nswap) in scans.items():
  wt=np.array([U1**int(np.sum(d!=0)) for d in D]); n=21; rng=np.random.default_rng(20261236); nev=0; ts=time.time(); best={key:(99,None,None) for key in ['R_J','R2','R_phi']}
  def ev(order):
   nonlocal nev
   st=lib.stats(D,wt,order,n); nev+=1
   for key in ['R_J','R2','R_phi']:
    if st[key]<best[key][0]: best[key]=(st[key],tuple(order),st)
   return st
  ev(list(range(n)))
  for _ in range(nint):
   counts=blocks[:]; total=sum(counts); order=[]
   while total>0:
    bi=rng.choice([i for i,c in enumerate(counts) if c>0]); off=sum(blocks[:bi])+(blocks[bi]-counts[bi]); order.append(off); counts[bi]-=1; total-=1
   ev(order)
  for _ in range(nrand): ev(rng.permutation(n).tolist())
  for _ in range(stages):
   ord0=list(best['R2'][1]); improved=False
   for _ in range(nswap):
    i,j=rng.choice(n,size=2,replace=False); o=ord0.copy(); o[i],o[j]=o[j],o[i]; before=best['R2'][0]; st=ev(o)
    if st['R2']<before-1e-13: improved=True
   if not improved: break
  out['scans'][name]={'n_eval':nev,'seconds':round(time.time()-ts,2),'min':{key:{'value':best[key][0],'order':list(best[key][1]),'EC':best[key][2]['EC'],'Rfull':best[key][2]['R_full'],'E_a':best[key][2]['E_a'],'C_full':best[key][2]['C_full']} for key in best}}
  print(name,'nev',nev,'sec',round(time.time()-ts,1),'min',{k:round(best[k][0],9) for k in best},flush=True)
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'02_order_scan.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote',out['seconds'])
if __name__=='__main__': main()
