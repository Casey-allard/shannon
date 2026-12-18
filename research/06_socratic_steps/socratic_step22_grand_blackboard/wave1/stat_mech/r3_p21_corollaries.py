import math

def L(seq):
    N=len(seq)-1; return sum(math.log(seq[i+1]/seq[i]) for i in range(N))/N
def R(seq):
    N=len(seq)-1; d=[7-2*seq[i+1]/seq[i] for i in range(N)]
    m=sum(d)/N; v=sum((x-m)**2 for x in d)/N
    return math.log((7-m)/2)-v/98, m, v, d

print('N  LHS         RHS         L-R        dbar       var   ');
for seq in [[1,3],[1,3,10],[1,3,10,33],[1,3,10,33,108],[1,3,10,33,108,367]]:
    N=len(seq)-1; r,m,v,d=R(seq); l=L(seq); print('%d  %.9f %.9f %+.3e  %.6f  %.6f'%(N,l,r,l-r,m,v))

print()
# N=6 with alpha6=12143 and alpha4=108,alpha5=367
for a6 in [1109,1150,1180,1200,1250,1300,12143]:
    seq=[1,3,10,33,108,367,a6]; l=L(seq); r,m,v,d=R(seq); print('a6=%5d: L-R=%+.3e %s'%(a6,l-r,'OK' if l<=r else 'VIOL'))

# find max a6 allowed for a4=108,a5=367 by bisection on log
lo,hi=1100.0,12143.0
for _ in range(80):
    mid=(lo+hi)/2; seq=[1,3,10,33,108,367,mid]; l=L(seq); r,m,v,d=R(seq)
    if l<=r: lo=mid
    else: hi=mid
print('max alpha6 allowed by N=6 P2.1 with alpha4=108,alpha5=367: %.3f'%lo)

# allowed (a4,a5) with a6=12143
print(); print('check (a4,a5) at a6=12143:')
for a4 in [108,109,110,112,114]:
    for a5 in [367,368,380,399]:
        seq=[1,3,10,33,a4,a5,12143]; l=L(seq); r,m,v,d=R(seq)
        print('  a4=%d a5=%d: L-R=%+.3e %s'%(a4,a5,l-r,'OK' if l<=r else 'VIOL'))

# N=5 inequality for alpha4 alternatives with a5=367
print(); print('N=5 with a4 varying, a5=367:')
for a4 in range(108,115):
    seq=[1,3,10,33,a4,367]; l=L(seq); r,m,v,d=R(seq); print(' a4=%d L-R=%+.3e %s'%(a4,l-r,'OK' if l<=r else 'VIOL'))
