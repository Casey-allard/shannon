import itertools,collections,json,time
P=7
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
def code(K,d): return (sum(K[0][j]*d[j] for j in range(9))%7)+7*(sum(K[1][j]*d[j] for j in range(9))%7)+49*(sum(K[2][j]*d[j] for j in range(9))%7)
A=collections.Counter()
for d in itertools.product((-1,0,1),repeat=9): A[code(K9,d)]+=1
S=[A[t] for t in range(343)]
def neg(t):
 # negate syndrome tuple encoded base7
 a=t%7;b=(t//7)%7;c=(t//49)%7; return ((-a)%7)+7*((-b)%7)+49*((-c)%7)
# D21 for s=(sA,sB): D=1681+A[-sA]*A[-sB]+A[sA]*A[sB]
hist=collections.Counter()
for sa in range(343):
 for sb in range(343):
  D=1681+S[neg(sa)]*S[neg(sb)]+S[sa]*S[sb]
  hist[D]+=1
print("independent D21 min",min(hist),"max",max(hist),"total",sum(hist.values()),"bins",len(hist))
print("hist head",sorted(hist.items())[:15])
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase53/pod_e_entropy/members/"
w3=json.load(open(base+"c7-e-w3/outputs/01_n21_shear_theory.json")); h3={int(k):v for k,v in w3["D21"]["hist"].items()}
print("w3 min/max/total/bins",min(h3),max(h3),sum(h3.values()),len(h3))
print("mismatched keys",len(set(hist)|set(h3))-sum(1 for k in set(hist)|set(h3) if hist.get(k)==h3.get(k)))
diff=[(k,hist.get(k),h3.get(k)) for k in sorted(set(hist)|set(h3)) if hist.get(k)!=h3.get(k)]
print("diff sample",diff[:20])
# verify w1 sample formula D values against observed D sample range and known s
def D_of(s):
 sa=s[0]*49+s[1]*7+s[2]; sb=s[3]*49+s[4]*7+s[5]
 return 1681+S[neg(sa)]*S[neg(sb)]+S[sa]*S[sb]
for s in [[0,0,0,0,0,0],[0,0,0,0,0,1],[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,1,0,0,0],[1,2,3,4,5,6],[3,3,3,3,3,3]]:
 print("s",s,"D",D_of(s))
