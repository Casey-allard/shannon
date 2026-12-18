import numpy as np, json
import importlib.util, io, contextlib
spec=importlib.util.spec_from_file_location("m","02_n2_repdata.py")
buf=io.StringIO()
with contextlib.redirect_stdout(buf):
    m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
G=m.G; MULT=m.MULT; NG=m.NG; ID=m.ID
# inverse
INV=np.zeros(NG,dtype=int)
for i in range(NG):
    INV[i]=np.where(MULT[i]==ID)[0][0]
# conjugacy classes
seen=set(); classes=[]
for i in range(NG):
    if i in seen: continue
    cl=set(int(MULT[MULT[g,i],INV[g]]) for g in range(NG))
    classes.append(sorted(cl)); seen |= cl
print("classes",len(classes),[len(c) for c in classes])
# class sum matrices in regular rep: (K_C)[g,h]=1 if g^-1 h in C
Ks=[]
for C in classes:
    K=np.zeros((NG,NG))
    cs=set(C)
    for g in range(NG):
        for h in range(NG):
            if int(MULT[INV[g],h]) in cs: K[g,h]=1.0
    Ks.append(K)
rng=np.random.default_rng(0)
t=rng.normal(size=len(classes))
X=sum(t[i]*Ks[i] for i in range(len(classes)))
w,V=np.linalg.eig(X)
w=np.real(w)
# cluster eigenvalues by rounding
order=np.argsort(w); ws=w[order]
clusters=[]; cur=[order[0]]
for idx in order[1:]:
    if abs(w[idx]-w[cur[-1]])<1e-6*max(1,abs(w[idx])): cur.append(idx)
    else: clusters.append(cur); cur=[idx]
clusters.append(cur)
print("num distinct eigenvalues",len(clusters),"mult sizes",sorted(len(c) for c in clusters))
d=[int(round(np.sqrt(len(c)))) for c in clusters]
print("dims",sorted(d),"sumsq",sum(x*x for x in d))
# idempotent projectors E_i = prod_{j!=i} (X-wj)/(wi-wj)
E=[]
for i,c in enumerate(clusters):
    wi=w[c[0]]
    P=np.eye(NG)
    for j,cj in enumerate(clusters):
        if j==i: continue
        P=P@(X-w[cj[0]]*np.eye(NG))/(wi-w[cj[0]])
    P=np.real(P)
    E.append(P)
# character table: chi_i(C) = trace(K_C E_i)/(|C| d_i)
chi=np.zeros((len(clusters),len(classes)))
for i,P in enumerate(E):
    for jc,C in enumerate(classes):
        chi[i,jc]=np.trace(Ks[jc]@P)/(len(C)*d[i])
print("character table dims order:",d)
# check orthogonality
for i in range(len(clusters)):
    for j in range(i,len(clusters)):
        ip=sum(len(classes[k])*chi[i,k]*np.conj(chi[j,k]) for k in range(len(classes)))/NG
        exp=1.0 if i==j else 0.0
        if abs(ip-exp)>1e-6: print("orth fail",i,j,ip)
print("sample chars")
for i in range(len(clusters)):
    print(d[i], np.round(chi[i,:],4))
np.save("n2_char_table.npy",chi); np.save("n2_class_sizes.npy",np.array([len(c) for c in classes]))
print("saved char table")
