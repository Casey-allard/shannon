import math
def L(seq):
    N=len(seq)-1; return sum(math.log(seq[i+1]/seq[i]) for i in range(N))/N
def R(seq):
    N=len(seq)-1; d=[7-2*seq[i+1]/seq[i] for i in range(N)]
    m=sum(d)/N; v=sum((x-m)**2 for x in d)/N
    return math.log((7-m)/2)-v/98, m, v, d
seqs=[[1,3],[1,3,10],[1,3,10,33],[1,3,10,33,108],[1,3,10,33,108,367],[1,3,10,33,108,367,1109],[1,3,10,33,108,367,1109,3686],[1,3,10,33,108,367,1109,3686,12143]]
for s in seqs:
    N=len(s)-1; l=L(s); r,m,v,d=R(s); print('N=%d L-R=%+.3e %s dbar=%.6f var=%.6f'%(N,l-r,'OK' if l<=r else 'VIOL',m,v))

print(); print('d sequence:', [round(x,4) for x in R([1,3,10,33,108,367,1109,3686,12143])[3]])
print()
# try to find max alpha6 with a4=108,a5=367; max a7 too etc
for idx in [5,6,7]:
    base=[1,3,10,33,108,367,1109,3686,12143][:idx+1]
    lo,hi=base[idx], 100000.0
    # just test doubling
    for mult in [1.0,1.001,1.01,1.05,1.1,1.2,1.5,2.0]:
        s=base[:-1]+[base[-1]*mult]; l=L(s); r,_,_,_=R(s); print('  n→%d x%.3f: L-R=%+.2e'%(idx,mult,l-r))
