import json, itertools, math, os
import numpy as np

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
SEEDS = {
 4: ROOT+"/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
 5: ROOT+"/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
 6: ROOT+"/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
 7: ROOT+"/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
J3670 = ROOT+"/research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"

def load_txt(path, d):
    pts = []
    with open(path) as fh:
        lines=list(fh)
    for line in lines:
        toks = line.split()
        if toks:
            assert len(toks)==d, (path, line)
            pts.append(tuple(int(t)%7 for t in toks))
    return pts

def load_json(path, d):
    with open(path) as fh:
        o=json.load(fh)
    assert o["d"]==d and len(o["vertices"])==o["size"]
    return [tuple(int(q)%7 for q in v) for v in o["vertices"]]

def check_ind(pts, d):
    S=set(pts)
    bad=0
    for p in pts:
        for e in itertools.product((0,1,6), repeat=d):
            if all(x==0 for x in e): continue
            q=tuple((p[i]+e[i])%7 for i in range(d))
            if q in S: bad+=1
    return bad//2

def fft_stats(pts, d):
    shp=(7,)*d
    x=np.zeros(shp,dtype=np.float64)
    for p in pts: x[p]=1.0
    M=len(pts); n=7**d
    xh=np.fft.fftn(x)
    a=np.abs(xh)
    amax=a.max()
    # max excluding principal
    aa=a.ravel().copy(); aa[0]=0
    a2=np.abs(xh)**2
    tot2=float(a2.sum())
    # coordinate category maps
    # in B0 coordinate if freq in {0,1,2,5,6}; outside if {3,4}
    G=np.indices(shp)
    outside=np.zeros(shp,dtype=bool)
    for j in range(d):
        outside |= ((G[j]==3)|(G[j]==4))
    cnt_out = np.zeros(shp,dtype=np.int16)
    for j in range(d):
        cnt_out += ((G[j]==3)|(G[j]==4)).astype(np.int16)
    # verify B0 constraint: zero on freq where all coords in {0,1,2,5,6}
    inB0=~outside
    maxB0=float(a[inB0 & (np.ones(shp,dtype=bool))].max()) if inB0.any() else 0.0
    # also check only coordinate count of +-1
    p1 = ((G==1)|(G==6)).sum(axis=0).astype(np.int16) if d>0 else None
    # mass by category: number of coords that are nonzero and not outside
    res={}
    res["M"]=M; res["n"]=n
    res["max_abs_xhat"]=float(amax)
    res["max_abs_xhat_over_M"]=float(amax/M)
    res["toptwo"]=float(2*amax*amax/tot2)
    res["l4_norm_M"]=float((a2*a2).sum()/(M**4))
    # mass by cnt_out
    tot=a2.sum()
    mass_by={}
    for k in range(d+1):
        mass_by[str(k)]=float(a2[cnt_out==k].sum()/tot)
    res["mass_by_outside_count"]=mass_by
    # mass by number of coords in {1,6} (weight 1)
    mass_p1={}
    for k in range(d+1):
        mass_p1[str(k)]=float(a2[p1==k].sum()/tot) if p1 is not None else 0
    res["mass_by_pm1_count"]=mass_p1
    # top few modes
    flat=np.argsort(a.ravel())[::-1][:6]
    tops=[]
    for idx in flat:
        idx=int(idx)
        coord=np.unravel_index(idx,shp)
        tops.append({"freq":[int(c) for c in coord],"abs_over_M":float(a[coord]/M)})
    res["top"]=tops
    mask0=np.ones(shp,dtype=bool); mask0[(0,)*d]=False
    res["max_B0_nonprincipal_over_M"]=float(a[inB0 & mask0].max()/M)
    res["B0_nonprincipal_massfrac"]=float(a2[inB0 & mask0].sum()/tot)
    res["principal_massfrac"]=float(a2[(0,)*d]/tot)
    return res

for d,path in SEEDS.items():
    pts=load_txt(path,d)
    st=fft_stats(pts,d)
    print("=== d",d,"file",os.path.basename(path),"badpairs",check_ind(pts,d))
    print(json.dumps(st,indent=1))
# 3670
pts=load_json(J3670,7)
st=fft_stats(pts,7)
print("=== d 7 3670 badpairs",check_ind(pts,7))
print(json.dumps(st,indent=1))
