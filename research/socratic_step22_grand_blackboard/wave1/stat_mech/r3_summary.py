import math, json
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); dhat=7-2*theta
alpha=[1,3,10,33,108,367]
d=[7-2*alpha[i+1]/alpha[i] for i in range(5)]
# Gamma lower bounds per n=0..4
GL=[1.0, 1/3, 0.4, 0.34005, 0.14125]
GU=[1.0, 1/3, 0.4, 0.454545, 0.203704]  # upper = d_n
def Q(G,N):
    ds=d[:N]; m=sum(ds)/N; v=sum((x-m)**2 for x in ds)/N
    return sum(G[:N])/N + (2*theta/98)*v, sum(G[:N])/N, v
print('theta',repr(theta),'dhat',repr(dhat))
print('N   Q_LB       meanG_LB   Var      Q_UB(d)')
for N in range(1,6):
    q,m,v=Q(GL,N); q2,_,_=Q(GU,N)
    print('%d  %.5f   %.5f   %.6f  %.5f'%(N,q,m,v,q2))
print()
print('finite-N P2.1 margins: -2.53e-4,-1.97e-4,-1.53e-4,-1.47e-4,-1.94e-4,-1.75e-4,-1.55e-4 (N=2..8)')
out={'theta':theta,'dhat':dhat,'alpha':alpha,'d':d,'Gamma_lb':GL,'Gamma_ub':GU,
     'Q_N':[{'N':N,'Q_lb':Q(GL,N)[0],'meanG_lb':Q(GL,N)[1],'var':Q(GL,N)[2],'Q_ub':Q(GU,N)[0]} for N in range(1,6)]}
json.dump(out, open('r3_holonomy_summary.json','w'), indent=1)
print('saved')
