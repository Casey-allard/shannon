import json, itertools
from qh_common import *
B=B_LINES[0]; S0set=S0(B); verts=verts2(); n=49
ADJ=[[False]*n for _ in range(n)]
for i in range(n):
    for j in range(n):
        if i!=j:
            d=((verts[j][0]-verts[i][0])%7,(verts[j][1]-verts[i][1])%7)
            ADJ[i][j]= d in S0set
with open('outputs/qh_cliques_aut.json') as f: d=json.load(f)
cl=d['cliques']
# verify each is a clique in looped Q
ok=True
for C in cl:
    for i in C:
        for j in C:
            if i!=j and not ADJ[i][j]: ok=False
print("all",len(cl),"sets are 8-cliques in Q:",ok)
cov=[0]*n
for C in cl:
    for i in C: cov[i]+=1
print("coverage min/max:",min(cov),max(cov),"sum coverage:",sum(cov),"|C|*#cliques:",len(cl)*8)
assert ok and min(cov)==max(cov)==8 and len(cl)==49
# row constraint proof: each selected pair (x,y) counted 8 times => 8|S|<=49*4
print("row-constraint sum: 8*|S| <= 49*4 = 196 -> |S| <= 24.5 -> integer |S| <= 24")
with open('outputs/q2_upper24_proof.txt','w') as f:
    f.write("Orbit of one 8-clique under Aut(Q) (49 translations*stabilizer 6) has 49 distinct 8-cliques.\n")
    f.write("Every vertex of Q lies in exactly 8 of them (uniform 8-fold cover).\n")
    f.write("For any independent S in Q^2 and any clique C of Q, the set Y_C={y: exists x in C with (x,y) in S}\n")
    f.write("is independent in Q (if y=y' or y~y' and x~x' then (x,y) would conflict with (x',y')).\n")
    f.write("Hence sum_{x in C, y} z_{xy} = |Y_C| <= alpha(Q)=4 for each clique C.\n")
    f.write("Summing over the 49 cliques counts each selected (x,y) exactly 8 times: 8|S| <= 49*4=196.\n")
    f.write("Therefore |S| <= 24.5, and since |S| is an integer, alpha(Q^2) <= 24.\n")
print("written outputs/q2_upper24_proof.txt")
