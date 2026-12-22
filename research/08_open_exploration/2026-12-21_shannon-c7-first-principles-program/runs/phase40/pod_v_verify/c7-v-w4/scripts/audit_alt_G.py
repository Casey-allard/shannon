#!/usr/bin/env python3
"""Independent audit of general n21 G=[I7|C14]: rank, hitting all F7^7 nonzero, MITM D, D-trie R2/Rphi/RJ/Rfull."""
import itertools,math,json,os
from collections import defaultdict
ROOT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
d=json.load(open(os.path.join(ROOT,"runs/phase40/pod_s_spectral/w4_alt_greedy/outputs/02_verify_eval.json"))); extra=d["candidates"]["new_alt_greedy_seed20261240"]["extra_columns"]; G=[[1 if i==r else 0 for i in range(7)]+[extra[j][r] for j in range(14)] for r in range(7)]; n=21;P=7
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
# rank mod7
M=[row[:] for row in G]; rank=0
for c in range(n):
 q=next((r for r in range(rank,7) if M[r][c]%P),None)
 if q is None: continue
 M[rank],M[q]=M[q],M[rank]; inv=pow(M[rank][c],-1,P); M[rank]=[(x*inv)%P for x in M[rank]]
 for r in range(7):
  if r!=rank and M[r][c]%P:
   f=M[r][c]; M[r]=[(M[r][j]-f*M[rank][j])%P for j in range(n)]
 rank+=1
# hitting: first7 identity; only vectors all entries in B={0,1,2,5,6} need check extra14 cols
B=[0,1,2,5,6]; B0=set([0,1,2,5,6]); bad=0; nz=0
for a in itertools.product(B,repeat=7):
 if a==(0,)*7: continue
 nz+=1
 ok=False
 for j in range(7,21):
  val=sum(a[r]*G[r][j] for r in range(7))%P
  if val in (3,4): ok=True; break
 if not ok: bad+=1
# MITM split10+11
def idx(dd,off=0):
 s=[0]*7
 for j,di in enumerate(dd):
  if di:
   i=off+j
   for r in range(7): s[r]=(s[r]+G[r][i]*di)%P
 return tuple(s)
L=defaultdict(list)
for dl in itertools.product((-1,0,1),repeat=10):
 L[idx(dl,0)].append(dl)
D=[]
for dr in itertools.product((-1,0,1),repeat=11):
 sr=idx(dr,10); need=tuple((-x)%P for x in sr)
 for dl in L.get(need,()): D.append(dl+dr)
weights=[u**sum(1 for x in dd if x) for dd in D]; Z=sum(weights)
Ea=sum(w*sum(1 for x in dd if x) for dd,w in zip(D,weights))/Z
target=Ea*ln(1/u); Cfull=sum((w/Z)**2 for w in weights)
# phi
def phi(C):
 if C>=1-1e-15: return 0.0
 best=1e9
 for mm in range(1,8):
  for k in range(1,mm):
   if C<1.0/mm-1e-12: continue
   d2=(C-1.0/mm)*mm/(k*(mm-k))
   if d2 < -1e-14: continue
   dl=math.sqrt(max(d2,0.0)); a=1.0/mm-k*dl/mm; b=a+dl
   if a< -1e-12: continue
   a=max(a,0.0)
   H=-k*(b*math.log(b) if b>0 else 0)-(mm-k)*(a*math.log(a) if a>0 else 0)
   if H<best: best=H
 return best
Eneg=[];Ephi=[];ECs=[]
for i in range(n):
 groups=defaultdict(lambda: defaultdict(float))
 for dd,w in zip(D,weights): groups[dd[:i]][dd[i]]+=w/Z
 Ei=0;En=0;Ep=0
 for pref,mp in groups.items():
  mass=sum(mp.values()); C=sum((v/mass)**2 for v in mp.values())
  Ei+=mass*C; En+=mass*(-ln(C)); Ep+=mass*phi(C)
 ECs.append(Ei); Eneg.append(En); Ephi.append(Ep)
R2=sum(Eneg)-target; Rphi=sum(Ephi)-target; RJ=sum(-ln(c) for c in ECs)-target; Rfull=-ln(Cfull)-target
out={"G":G,"rank":rank,"bad_among_B7_nonzero":bad,"bad_among_B7_nonzero_count":nz,"hitting_all_823542":bad==0,"D_size":len(D),"weight_hist":{str(w):sum(1 for dd in D if sum(1 for x in dd if x)==w) for w in sorted(set(sum(1 for x in dd if x) for dd in D))},"Z":Z,"Ea":Ea,"Cfull":Cfull,"target":target,"R2":R2,"R_phi":Rphi,"R_J":RJ,"R_full":Rfull,"H_minus_L21":14*ln(7)-21*ln(7/(1+2*u)),"PodS_w4_reported":{"R2":1.0352919622439192,"R_phi":1.5555065450925474,"R_J":0.7942995074086605,"R_full":-0.8292007465719813,"D_size":8609,"Ea":8.181779370661225,"Cfull":0.01852297966988521,"target":4.817943919974724}}
print(json.dumps(out,indent=2,default=str))
