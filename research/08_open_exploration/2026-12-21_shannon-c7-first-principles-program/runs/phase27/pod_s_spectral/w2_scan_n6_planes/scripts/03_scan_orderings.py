#!/usr/bin/env python3
r"""Exact scan of all coordinate orderings (720 permutations) of each hitting 2D plane orbit
for R_J, R2, R_phi using translation-invariant row distribution r on L=H cap D6."""
import itertools, json, math, functools, time
from pathlib import Path
P=7; U1=1/(2*math.cos(math.pi/7)); LN=math.log(1/U1); C0=0.40488174868787347
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
@functools.lru_cache(maxsize=None)
def phi_round(Cr):
    C=min(1.0,max(1.0/7.0,float(Cr))); best=float('inf')
    for m in range(1,8):
        if abs(C-1.0/m)<1e-12: best=min(best,math.log(m))
        if m==1: continue
        for k in range(1,m):
            pp=k/m; var=C/m-1.0/(m*m)
            if var<-1e-14: continue
            var=max(0.0,var); d=math.sqrt(var/(pp*(1.0-pp))); b=1.0/m+(1.0-pp)*d; a=1.0/m-pp*d
            if a<-1e-12 or b<-1e-12: continue
            a=max(a,0.0); b=max(b,0.0); H=-(k*b*math.log(b) if b>0 else 0.0)
            if a>0: H-=((m-k)*a*math.log(a))
            best=min(best,H)
    return best
def phi(C): return phi_round(round(float(C),11))
D6=list(itertools.product([0,1,6],repeat=6))
def L_from_rows(rows):
    # rows ordered length6 of (w0,w1); L={d in D6: sum w0*d=0 and w1*d=0}
    return [d for d in D6 if sum(rows[i][0]*d[i] for i in range(6))%P==0 and sum(rows[i][1]*d[i] for i in range(6))%P==0]
def row_values(rows, rvals):
    # rvals dict d->weight normalized; sequential EC_i, Eneg, Ephi along coordinate order rows[0..5]
    # d digits values are 0,1,6; map to -1/0/1 for ease
    EC=[0.0]*6; Eneg=[0.0]*6; Ephi=[0.0]*6
    L=list(rvals.keys()); wts=[rvals[d] for d in L]; Z=sum(wts); r=[w/Z for w in wts]
    for i in range(6):
        groups={}
        for d,w in zip(L,r):
            pref=tuple(d[:i]); key=(pref,d[i]); groups[key]=groups.get(key,0.0)+w
        # group by prefix
        prefs=set(k[0] for k in groups)
        for pref in prefs:
            mass=sum(groups[(pref,a)] for a in range(P) if (pref,a) in groups)
            if mass<=0: continue
            C=sum((groups.get((pref,a),0.0)/mass)**2 for a in range(P) if (pref,a) in groups)
            EC[i]+=mass*C; Eneg[i]+=mass*(-math.log(C)); Ephi[i]+=mass*phi(C)
    return EC,Eneg,Ephi
d1=json.load(open(OUT/'01_plane_orbits.json'))
out={'orbits':[],'n_permutations_total':0}
for oi,rec in enumerate(d1['orbits']):
    rows=[tuple(r) for r in rec['rep_rows']]; target=rec['target']; t=time.time()
    # unique permutations of row list (rows should be distinct; use set)
    perms=sorted(set(itertools.permutations(rows)))
    best={'R_J':(1e9,None),'R2':(1e9,None),'R_phi':(1e9,None)}; worst={'R_J':(-1e9,None),'R2':(-1e9,None),'R_phi':(-1e9,None)}
    vals=[]
    for perm in perms:
        L=L_from_rows(perm)
        rvals={d:U1**sum(1 for x in d if x!=0) for d in L}
        EC,Eneg,Ephi=row_values(perm,rvals)
        rj=float(-sum(math.log(x) for x in EC)-target); r2=float(sum(Eneg)-target); rp=float(sum(Ephi)-target)
        vals.append((rj,r2,rp,perm))
        for nm,v in [('R_J',rj),('R2',r2),('R_phi',rp)]:
            if v<best[nm][0]: best[nm]=(v,perm)
            if v>worst[nm][0]: worst[nm]=(v,perm)
    orow={'orbit':oi,'rep_rows':rec['rep_rows'],'target':target,'R_full':rec['R_full'],'C_full':rec['C_full'],'E_adj':rec['E_adj'],
          'n_perms':len(perms),'permutations':[list(p) for p in perms],
          'R_J_values':[v[0] for v in vals],'R2_values':[v[1] for v in vals],'R_phi_values':[v[2] for v in vals],
          'min':{k:{'value':best[k][0],'rows_order':[list(r) for r in best[k][1]]} for k in best},
          'max':{k:{'value':worst[k][0],'rows_order':[list(r) for r in worst[k][1]]} for k in worst},
          'any_nonpositive':bool(min(v[0] for v in vals)<=0 or min(v[1] for v in vals)<=0 or min(v[2] for v in vals)<=0),
          'seconds':round(time.time()-t,2)}
    out['orbits'].append(orow); out['n_permutations_total']+=len(perms)
    print('orbit',oi,'nperm',len(perms),'min R_J',best['R_J'][0],'min R2',best['R2'][0],'min Rphi',best['R_phi'][0],'sec',orow['seconds'],flush=True)
    with open(OUT/'03_orderings_scan.json','w') as f: json.dump(out,f,indent=2)
out['global_min']={k:min((o['min'][k]['value'],o['orbit']) for o in out['orbits']) for k in ['R_J','R2','R_phi']}
out['global_max']={k:max((o['max'][k]['value'],o['orbit']) for o in out['orbits']) for k in ['R_J','R2','R_phi']}
out['any_nonpositive_all']=any(o['any_nonpositive'] for o in out['orbits'])
with open(OUT/'03_orderings_scan.json','w') as f: json.dump(out,f,indent=2)
print('GLOBAL MIN',out['global_min'],'ANY_NONPOS',out['any_nonpositive_all'])
# check lead original value appears in orbit6 scan
lead=[.10564876689945879,.19025347302613493,.32882005056803254]
print('orbit6 min distances to lead values', [min(abs(v-lead[j]) for v in out['orbits'][6][['R_J_values','R2_values','R_phi_values'][j]]) for j in range(3)])
