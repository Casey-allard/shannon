
import numpy as np, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=4; od=S.orbit_data(n)
A=od['A']; V=od['V']; zero=(0,)*n
for v in [0,1,2]:
    i=int(od['rx'][v]); j=int(od['ry'][v])
    print('orbit',v,'rep',A[i],A[j],'slice len',od['ends'][v]-od['starts'][v])
    print('   first few pairs:', [(A[int(t)//od['m']],A[int(t)%od['m']]) for t in od['flat_sorted'][od['starts'][v]:od['starts'][v]+5]])
for var in [1,2]:
    dl=od['ds_of_var'][var]
    print('rho2 var',var,'orbit size',len(dl),'first d',V[dl[0]], 'all', [V[j] for j in dl][:8])
# compare: for boundary orbit v=2, what's its shape?
v=2; i=int(od['rx'][v]); j=int(od['ry'][v]); print('v2 rep',A[i],A[j], 'x==0?',A[i]==zero,'y==0?',A[j]==zero,'x==y?',A[i]==A[j])
# Also see which target eq says: 
print([ (k,od['eqs'][k]) for k in range(len(od['eqs'])) if od['eqs'][k][0]==33])
