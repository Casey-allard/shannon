import itertools,time,sys
from fractions import Fraction as F
from probe_exact import q_exact_support, strong
from probe_n6 import all_unlabeled_orbit, alpha_bruteforce, alpha_milp

t0=time.time()
tight=[]
for n in range(2,7):
    gs=all_unlabeled_orbit(n)
    for gi,A in enumerate(gs):
        q,x,S,sing=q_exact_support(A)
        if q.denominator==1 and False: pass
        al=alpha_bruteforce(A)
        if q==F(1,al):
            tight.append({"n":n,"gi":gi,"A":A,"q":str(q),"alpha":al})
print("tight total n=2..6:",len(tight),"time",round(time.time()-t0,2),flush=True)
# pairs with replacement, product size <=36
pairs=[]
for i in range(len(tight)):
    for j in range(i,len(tight)):
        if tight[i]["n"]*tight[j]["n"]<=36:
            pairs.append((i,j))
print("pairs to test",len(pairs),flush=True)
found=[]
t1=time.time()
for idx,(i,j) in enumerate(pairs):
    G=tight[i]; H=tight[j]
    P=strong(G["A"],H["A"])
    ap=alpha_milp(P)
    if ap is None:
        print("MILP fail",G["n"],G["gi"],H["n"],H["gi"],flush=True); continue
    if ap>G["alpha"]*H["alpha"]:
        rec={"G":[G["n"],G["gi"],G["alpha"],G["q"]],"H":[H["n"],H["gi"],H["alpha"],H["q"]],"alpha_prod":ap,"product_size":len(P)}
        found.append(rec); print("SUPERMULTIPLICATIVE ALPHA:",rec,flush=True)
    if (idx+1)%200==0: print("progress",idx+1,"/",len(pairs),"elapsed",round(time.time()-t1,1),flush=True)
print("done",len(pairs),"time",round(time.time()-t1,2),"found",len(found),flush=True)
for rec in found: print(rec)
