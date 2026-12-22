import json,hashlib,collections,sys,os,time
p=sys.argv[1]
raw=open(p,'rb').read(); print("file",p,"bytes",len(raw),"sha256",hashlib.sha256(raw).hexdigest())
d=json.load(open(p)); rows=d["rows"] if isinstance(d,dict) else d
print("count_field",d.get("count") if isinstance(d,dict) else None,"rows",len(rows))
ss=collections.Counter(tuple(int(x) for x in r[:6]) for r in rows); print("unique_s",len(ss),"dups",sum(1 for k,v in ss.items() if v>1))
# canonical check s=0 or s<-s lex
def neg(s): return tuple((-x)%7 for x in s)
bad=[]
for r in rows:
 s=tuple(int(x) for x in r[:6]); n=neg(s)
 if not (s==(0,)*6 or s<n): bad.append(s)
print("canonical_bad",len(bad),bad[:3])
# counts and stats
rps=[float(r[8]) for r in rows]; r2s=[float(r[7]) for r in rows]; Ds=[int(r[6]) for r in rows]
print("Rphi_min",min(rps),"max",max(rps),"R2_min",min(r2s),"max",max(r2s),"D_min",min(Ds),"D_max",max(Ds),"D_unique",len(set(Ds)))
print("counts_zeroRphi",sum(x<=0 for x in rps),"below_n21old",sum(x<1.011856245252 for x in rps),"below_n18",sum(x<0.859365582298 for x in rps),"below_n9",sum(x<0.429682791149 for x in rps),"R2neg",sum(x<0 for x in r2s))
print("below_n21old_strict",sum(x<1.0118562452516464-1e-15 for x in rps))
bestR=min(rows,key=lambda r:float(r[8]));best2=min(rows,key=lambda r:float(r[7]));print("bestRphi",bestR);print("bestR2",best2)
# histogram D and Rphi coarse
print("D_min_best",[(k,v) for k,v in collections.Counter(Ds).items() if k in (min(Ds),max(Ds))])
# hash canonical sorted rows (s,D,R2,Rphi,RJ,Rfull repr)
canon=sorted(tuple(r[:11]) for r in rows)
h=hashlib.sha256(json.dumps(canon,separators=(',',':')).encode()).hexdigest();print("canonical_sorted_sha256",h)
# missing canonical? count expected58825 unique; check all canonical in range
print("expected58825_ok",len(ss)==58825)
