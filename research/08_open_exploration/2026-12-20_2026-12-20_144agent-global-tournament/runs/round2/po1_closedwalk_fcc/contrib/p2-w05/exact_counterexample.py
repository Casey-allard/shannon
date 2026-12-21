from fractions import Fraction
import itertools, math

# exact weights: c4(C7)=19, c5(C7)=51, w = 19^3 / 51^(223/100)
# verify w > 427/400 exactly by integer arithmetic:
lhs = (19**3)**100 * 400**100   # (6859*400)^100
rhs = 427**100 * 51**223
print('w > 427/400 exact?', lhs > rhs)
# also w>1: 6859^100 > 51^223
print('w > 1 exact?', (19**3)**100 > 51**223)

alpha = Fraction(27,200); beta = Fraction(73,100)
b=[alpha,beta,beta,alpha,alpha,alpha,alpha]
# C7 adjacency
n=7
adj=[[(i-j)%7 in (1,6) for j in range(n)] for i in range(n)]
# all maximal independent sets size3
mis=[]
for comb in itertools.combinations(range(n),3):
    if all(not adj[i][j] for i,j in itertools.combinations(comb,2)):
        mis.append(comb)
print('MIS count',len(mis),'all max sums:',[sum(b[v] for v in S) for S in mis])
print('max STAB(C7)^circ sum',max(sum(b[v] for v in S) for S in mis),'<=1',max(sum(b[v] for v in S) for S in mis)<=1)
# also all independent sets subsets of MIS; max sum at MIS
# QSTAB^circ edge representation: mu_e coefficients
mu={}
# symmetric edges: e0=(0,1): alpha/2 etc; compute directly assign per edge?
a=alpha/2; bb=beta-alpha/2
# set mu on edges e0..e6: a,b,a,a,a,a,a? Let's map: b symmetric: e0=a,e2=a; e1=b; e3=c=a,e6=c=a; e4=d=a,e5=d=a
mus=[a,bb,a,a,a,a,a]
print('sum mu=',sum(mus),'w lower 427/400=',Fraction(427,400),'sum mu < 427/400?',sum(mus)<Fraction(427,400))
print('sum mu <= w? certified since sum mu =427/400 < w:',sum(mus)==Fraction(427,400))
# coverage at each vertex: incident edges e_{v-1},e_v
for v in range(n):
    cov=mus[(v-1)%n]+mus[v]
    print('v',v,'b',b[v],'cov',cov,'equal',cov==b[v])
# independent set I in C7 strong C7
I=[(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,1),(4,5),(5,3),(6,5)]
ok=True
for (u,v),(up,vp) in itertools.combinations(I,2):
    # adjacency in strong product: (u==up or adj[u][up]) and (v==vp or adj[v][vp]) and not same
    a=((u==up) or adj[u][up]) and ((v==vp) or adj[v][vp])
    if a: ok=False; print('BAD', (u,v),(up,vp))
print('I independent in C7 boxtimes C7?',ok,'size',len(I))
W=sum(b[u]*b[v] for u,v in I)
print('weight=',W, float(W), '>1?',W>1)
# also verify STAB(C7^2) violation: b⊗c vector weight on I
