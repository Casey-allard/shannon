#!/usr/bin/env python3
"""Independent check of w3 phase-1 exact rational D4 certificates (16 candidates)
plus T_Q4 Q=Q~=4 and the T_Q4 / T_cover maps-only Jacobian rank 40 caveat."""
import sys, os, json, itertools
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import phase1_audit as PA
import check_dominance_cert as CD
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
T=os.path.join(ROOT,'runs','phase1','pod_t_tensor','agents')
# candidates from w3 p1_candidates (13 certs)
sys.path.insert(0,os.path.join(T,'c7-t-w3','scripts'))
import p1_candidates
cands=p1_candidates.get_candidates()
d13=json.load(open(os.path.join(T,'c7-t-w3','outputs','p1_d4_certificates.json')))
d6=json.load(open(os.path.join(T,'c7-t-w3','outputs','p1_extend77.json')))
inv=json.load(open(os.path.join(T,'c7-t-w2','outputs','phase1_invariants.json')))
out={'p1_d4_verified':{},'p1_extend77_verified':{}}
def verify(name,Tdict,cert):
    maps=[[[F(x) for x in row] for row in M] for M in cert['maps_rational']]
    res=PA.check_subrank_cert_Q(Tdict,maps[0],maps[1],maps[2],k=4)
    out['p1_d4_verified'][name]=res['ok'] if name in d13['candidates'] else None
    return res['ok'],cert['method']
for name,c in d13['candidates'].items():
    cert=c.get('exact_D4_certificate')
    if not cert: continue
    Tfull,_=cands[name]
    Td={(i,j,k):Tfull[i][j][k] for i in range(7) for j in range(7) for k in range(7) if Tfull[i][j][k]!=0}
    ok,method=verify(name,Td,cert)
    out['p1_d4_verified'][name]={'ok':ok,'method':method,'nnz':len(Td)}
for fam in ['357','367','567']:
    name=f'T_O20_extraheavy_allones_{fam}'
    Td={(v,v,v):F(1) for v in range(7)}
    for t in inv[fam]['O20_extraheavy']: Td[tuple(t)]=F(1)
    cert=d6['candidates'][name]['exact_D4_certificate']
    ok,method=verify(name,Td,cert)
    out['p1_extend77_verified'][name]={'ok':ok,'method':method,'nnz':len(Td)}
# T_Q4 Q=Q~=4
Tq={(v,v,v):F(1) for v in range(7)}
for t in [(0,0,1),(1,1,0),(2,2,3),(3,3,2),(4,4,5),(5,5,4),(5,5,6)]: Tq[t]=F(-1)
W=[0,2,4,6]; P=[[F(1) if a==W[i] else F(0) for a in range(7)] for i in range(4)]
res=PA.check_subrank_cert_Q(Tq,P,P,P,k=4)
def cl(u,v): return u==v or (u-v)%7 in (1,6)
def K3(t): return cl(t[0],t[1]) and cl(t[0],t[2]) and cl(t[1],t[2])
Pm=[[1 if a==W[i] else 0 for a in range(7)] for i in range(4)]
audQ4=CD.audit(Tq,Pm,Pm,Pm,K3)
# T_cover maps-only rank at its projection maps
Tcov={}
for Cc in ([0,1],[2,3],[4,5],[6]):
    for t in itertools.product(Cc,repeat=3): Tcov[t]=Tcov.get(t,F(0))+1
Pcov=[[1 if a==W[i] else 0 for a in range(7)] for i in range(4)]
audcov=CD.audit(Tcov,Pcov,Pcov,Pcov,K3)
out['T_Q4']={'exact_D4':res['ok'],'maps_only_jacobian_rank':audQ4['rank_maps_only'],'open_dominance_from_IFT':audQ4['open_dominance_from_IFT']}
out['T_cover']={'maps_only_jacobian_rank_at_projection':audcov['rank_maps_only']}
print(json.dumps(out,indent=1))
json.dump(out,open(os.path.join(HERE,'..','outputs','verify_w3_certs.json'),'w'),indent=1)
