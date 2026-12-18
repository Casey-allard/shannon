import numpy as np, random, collections, itertools
w=np.exp(2j*np.pi/7)
lines=[l.strip() for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
codes=[set((int(t)//7,int(t)%7) for t in l.split()) for l in lines]
freqs=[(a,b) for a in range(7) for b in range(7) if (a,b)!=(0,0)]
def M(C): return max(abs(sum(w**((a*x+b*y)%7) for x,y in C)) for a,b in freqs)/len(C)
obs=np.array([M(C) for C in codes])
print("optima M: mean", obs.mean(), "min", obs.min(), "unique", np.unique(np.round(obs,4)))
random.seed(0)
allpts=[(i,j) for i in range(7) for j in range(7)]
null=[]
for _ in range(2000):
    C=random.sample(allpts,10); null.append(M(C))
null=np.array(null)
print("random 10-subsets M: mean", null.mean(), "q99", np.quantile(null,.99), "max", null.max())
print("fraction random with M>=0.7115:", (null>=obs.min()-1e-9).mean())
# upper tail
for t in [0.6,0.65,0.7,0.7115,0.74,0.7741]:
    print(t, "random frac >= t:", (null>=t).mean(), " optima frac >=:", (obs>=t-1e-9).mean())
# Also: for each optimum, the 3 M values: split; and count top-frequency equal to line normal (784)
print("M class counts", collections.Counter(np.round(obs,3)))
