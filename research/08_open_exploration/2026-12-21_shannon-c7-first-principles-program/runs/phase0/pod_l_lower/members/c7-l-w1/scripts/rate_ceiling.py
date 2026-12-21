"""Rate-budget / ceiling arithmetic for row-substitution towers.
All logs are natural.  Exact big-integer comparisons where feasible.
"""
import math
from fractions import Fraction

J={2:134753,3:49496015,4:18185380033,5:6682859228271,6:2456189458577209,7:902812024252777885,8:331856025848216749705,9:121990820188987232003439}
Q={2:27512,3:12858747,4:5424238700,5:2171271876875,6:842636000930544,7:320228526850747723,8:119999581753935568736,9:44514409280340766058759}
Jp={3:49493967,4:18183295169,5:6681442323567,6:2455387802572601}
Qp={3:12905723,4:5463725100,5:2193854783755,6:853568090850992}
M=139381944687785834540912851152864644738977536423428972831229760236434648480675807511820607443843232929525011026461171897379035377391156373708237070147804103725624931342461756759763941832434960135470234681527180864209086762134689046394589427894911185911294355324023259314947278280163819750574438560068705330991904052565353311880282334033327482580352994101313217
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
L=700
N=22001
k=L//5
R0=math.exp(math.log(367)/5)
rM=math.exp(math.log(M)/L)
rside=max([math.exp(math.log(J[i])/(5*i)) for i in J]+[math.exp(math.log(Jp[i])/(5*i)) for i in Jp])
kbest=max(J, key=lambda i:J[i]**(1.0/(5*i)))
print("== constants ==")
print("theta                 =",repr(theta))
print("R0=367^(1/5)          =",repr(R0))
print("rM=M^(1/700)          =",repr(rM))
print("rho_side=max block rate=",repr(rside),"attained at k=",kbest)
print("theta-R0 =",theta-R0,"; theta-rM =",theta-rM,"; rM-R0 =",rM-R0)
print("log(theta/R0) =",math.log(theta/R0),"; log(theta/rM) =",math.log(theta/rM),"; log(rM/R0) =",math.log(rM/R0))
print("theta^700 / M =",math.exp(700*math.log(theta)-math.log(M)))
print()
print("== single-level ceiling for the 10-position layout with at most N=22001 rows ==")
mu=math.log(N)/L
print("mu = log(N)/L =",mu,"; exp(mu)=N^(1/700) =",math.exp(mu))
for name,r in [("R0",R0),("rho_side",rside),("rM",rM)]:
    print(f"  bound with block rate {name}: {r*math.exp(mu):.12f}  (<theta: {r*math.exp(mu)<theta}),  theta-bound={theta-r*math.exp(mu):.6f}")
print("threshold block rate for reaching theta at fixed layout: rho_theta=theta*e^(-mu) =",theta*math.exp(-mu))
print("ratio (theta/(rho_side*N^(1/700)))^700 =",math.exp(700*math.log(theta/(rside*math.exp(mu)))))
print("ratio (theta/(R0*N^(1/700)))^700 =",math.exp(700*math.log(theta/(R0*math.exp(mu)))))
print()
print("== iterated scaled layout: k=140 base blocks per output row ==")
# base profile length 5, degree k=140, M=22001 rows per level
ce_base=R0*math.exp(math.log(N)/(5*(k-1)))
ce_paper=rM*math.exp(math.log(N)/(L*(k-1)))
print("from seed R0, L0=5, degree 140, M=22001: ceiling =",f"{ce_base:.12f}","<theta:",ce_base<theta,"gap",theta-ce_base)
print("   log-limit = log(R0)+log(N)/(5*(k-1)) =",math.log(R0)+math.log(N)/(5*(k-1)))
print("   i.e. R0 * N^(1/695) =",R0*math.exp(math.log(N)/695))
print("from reported level-1 rate rM, L1=700, degree 140, M=22001: ceiling =",f"{ce_paper:.12f}","<theta:",ce_paper<theta,"gap",theta-ce_paper)
print("   i.e. rM * N^(1/97300) =",rM*math.exp(math.log(N)/97300))
print()
print("== row-multiplicity price needed to reach theta ==")
print("single level from rho_side: N >= (theta/rho_side)^700 =",math.exp(700*math.log(theta/rside)))
print("single level from R0:       N >= (theta/R0)^700      =",math.exp(700*math.log(theta/R0)))
print("iterated from R0 (695):      N >= (theta/R0)^695      =",math.exp(695*math.log(theta/R0)))
print("iterated from rM (97300):    N >= (theta/rM)^97300    = exp(",97300*math.log(theta/rM),")")
print("actual N=22001; ratios:")
print("  needed_single/22001 =",math.exp(700*math.log(theta/rside))/N)
print("  needed_iter_base/22001 =",math.exp(695*math.log(theta/R0))/N)
print()
print("== headroom of the fixed-layout ceiling over the actual M ==")
ceil_fixed=rside*math.exp(mu)
print("single-level ceiling / rM =",ceil_fixed/rM,"; in M units ^700 =",math.exp(700*math.log(ceil_fixed/rM)))
print("theta^700 / ceiling^700 =",math.exp(700*math.log(theta/ceil_fixed)))
print("2.746e5 is needed; allowed headroom (ceiling/M) =",math.exp(700*math.log(ceil_fixed/rM)))
print()
print("== per-level budget bookkeeping ==")
print("required extra log budget from R0 to theta:",math.log(theta/R0))
print("paper single level contribution mu:",mu)
print("remaining after paper level:",math.log(theta/R0)-mu,"; paper tail (fixed M, k=140) =",math.log(N)/(L*(k-1)))
print("sum paper-level + tail =",mu+math.log(N)/(L*(k-1)), "vs required",math.log(theta/R0))
print("shortfall in log units:",math.log(theta/R0)-(mu+math.log(N)/(L*(k-1))))
# exact check of arithmetic for lambda*786432
print()
print("== exact sanity: 15.575061*786432-10813440 ==",Fraction(15575061,10**6)*786432-10813440)
