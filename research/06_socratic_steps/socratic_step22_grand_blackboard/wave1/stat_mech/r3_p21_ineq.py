import math
import numpy as np

def lhs(seq):
    N=len(seq)-1
    return sum(math.log(seq[i+1]/seq[i]) for i in range(N))/N
def rhs(ds):
    N=len(ds); m=sum(ds)/N; v=sum((x-m)**2 for x in ds)/N
    return math.log((7.0-m)/2.0)-v/98.0, m, v
def dseq(seq):
    return [7.0-2.0*seq[i+1]/seq[i] for i in range(len(seq)-1)]

alpha=[1,3,10,33]
N=4; ds=dseq(alpha); L=lhs(alpha); R,m,v=rhs(ds)
print('N=4 alpha=1,3,10,33: LHS=%.12f RHS=%.12f diff=%.3e (LHS-RHS)'%(L,R,L-R))
print('  d=',ds,' mean=%.6f var=%.6f'%(m,v))

# find max alpha4 allowed by inequality at N=4
for a4 in range(106,120):
    seq=[1,3,10,33,a4]; L=lhs(seq); R,m,v=rhs(dseq(seq))
    print('a4=%3d: L=%.9f R=%.9f L-R=%+.3e %s'%(a4,L,R,L-R,'OK' if L<=R+1e-15 else 'VIOL'))

print()
# N=5 with alpha4=108 and various alpha5
for a5 in [367,368,380,390,399,400]:
    seq=[1,3,10,33,108,a5]; L=lhs(seq); R,m,v=rhs(dseq(seq)); print('a5=%3d: L=%.9f R=%.9f L-R=%+.3e %s'%(a5,L,R,L-R,'OK' if L<=R+1e-15 else 'VIOL'))
print()
for a5 in [367]:
    seq=[1,3,10,33,108,a5]; L=lhs(seq); R,m,v=rhs(dseq(seq)); print('detail a5=367 d=',dseq(seq),' m=%.8f v=%.8f'%(m,v), 'L=%.12f R=%.12f'%(L,R), 'diff=%.3e'%(L-R))
print()
# N=6 possibilities with alpha6=1109..12143
for a6 in [1109,1118,1200,12143]:
    seq=[1,3,10,33,108,367,a6]; L=lhs(seq); R,m,v=rhs(dseq(seq)); print('a6=%5d: L=%.9f R=%.9f L-R=%+.3e %s'%(a6,L,R,L-R,'OK' if L<=R+1e-15 else 'VIOL'))