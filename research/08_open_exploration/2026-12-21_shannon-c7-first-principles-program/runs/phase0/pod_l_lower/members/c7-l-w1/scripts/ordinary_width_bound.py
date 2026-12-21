"""Rigorous upper bound on ordinary-tuple letter sizes for widths 5k, k<=35.
MaxVec[k] = componentwise max over width-k binary trees (monotone upper bound DP).
Exact integer arithmetic.
"""
import math
TABLE = {
 'B': [('B','B'),('H','D'),('V','A'),('D','V'),('A','H')],
 'N': [('N','N'),('A','A'),('A','D'),('D','A'),('D','D')],
 'A': [('A','N'),('N','D')],
 'D': [('D','N'),('N','A')],
 'O': [('O','N'),('N','O')],
 'H': [('H','N'),('N','V')],
 'V': [('V','N'),('N','H')],
}
ORDER=['B','N','A','D','O','H','V']
seed={'B':359,'N':322,'A':19,'D':26,'O':8,'H':8,'V':8}
def F(x,y):
    return {a:sum(x[l]*y[r] for l,r in TABLE[a]) for a in ORDER}
K=35
seedflip={'B':359,'N':322,'A':26,'D':19,'O':8,'H':8,'V':8}
MV={1:{a:max(seed[a],seedflip[a]) for a in ORDER}}
for k in range(2,K+1):
    best={a:0 for a in ORDER}
    for i in range(1,k):
        j=k-i
        z=F(MV[i],MV[j])
        for a in ORDER:
            if z[a]>best[a]: best[a]=z[a]
    MV[k]=best
print("k maxletter rate^(1/5k) [componentwise upper bound]")
best_rate=0; best_pair=None
for k in range(1,K+1):
    for a in ORDER:
        r=math.exp(math.log(MV[k][a])/(5*k))
        if r>best_rate: best_rate=r; best_pair=(k,a,MV[k][a])
    if k in (1,2,3,4,5,6,7,8,9,10,11,15,16,20,25,30,35):
        km=max(ORDER,key=lambda a:MV[k][a])
        print(k, km, f"{math.exp(math.log(MV[k][km])/(5*k)):.12f}", "B=",f"{math.exp(math.log(MV[k]['B'])/(5*k)):.12f}")
print("max over k<=35, all letters: rate=",best_rate,"at",best_pair[0],best_pair[1])
print("balanced B limit earlier: 3.258627536283099")
# side code rates
J={2:134753,3:49496015,4:18185380033,5:6682859228271,6:2456189458577209,7:902812024252777885,8:331856025848216749705,9:121990820188987232003439}
Jp={3:49493967,4:18183295169,5:6681442323567,6:2455387802572601}
rside=max([math.exp(math.log(J[i])/(5*i)) for i in J]+[math.exp(math.log(Jp[i])/(5*i)) for i in Jp])
print("rho_side=",rside)
rho_actual=max(best_rate,rside)
print("max block rate for layout blocks (widths<=175):",rho_actual)
N=22001; L=700
ce=rho_actual*math.exp(math.log(N)/L)
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
print("ceiling rho_actual*N^(1/700)=",ce,"theta=",theta,"<theta:",ce<theta,"gap",theta-ce)
# also at k=8,16,11,35 only (the layout block widths in five-letter units)
print("rates at actual total widths k in {8,11,16,35}:")
for k in [8,11,16,35]:
    km=max(ORDER,key=lambda a:MV[k][a])
    print(" k=",k,"max letter",km,f"{math.exp(math.log(MV[k][km])/(5*k)):.12f}","B",f"{math.exp(math.log(MV[k]['B'])/(5*k)):.12f}")
