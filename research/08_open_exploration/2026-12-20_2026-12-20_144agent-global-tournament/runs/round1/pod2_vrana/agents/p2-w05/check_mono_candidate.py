import math
t=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
tb=7/t
sq5=math.sqrt(5)
# exact base invariants on nine gate graphs: n, theta, theta_bar, alpha, alpha_bar, chibarf, chibarf_bar
tab={
'Kbar_2':dict(n=2,theta=2,theta_bar=1,alpha=2,alpha_bar=1,chibarf=2,chibarf_bar=1),
'Kbar_3':dict(n=3,theta=3,theta_bar=1,alpha=3,alpha_bar=1,chibarf=3,chibarf_bar=1),
'Kbar_4':dict(n=4,theta=4,theta_bar=1,alpha=4,alpha_bar=1,chibarf=4,chibarf_bar=1),
'C5':dict(n=5,theta=sq5,theta_bar=sq5,alpha=2,alpha_bar=2,chibarf=2.5,chibarf_bar=2.5),
'C7':dict(n=7,theta=t,theta_bar=tb,alpha=3,alpha_bar=2,chibarf=3.5,chibarf_bar=7/3),
'Cbar7':dict(n=7,theta=tb,theta_bar=t,alpha=2,alpha_bar=3,chibarf=7/3,chibarf_bar=3.5),
'C5_sq':dict(n=25,theta=5.0,theta_bar=5.0,alpha=5,alpha_bar=4,chibarf=6.25,chibarf_bar=5.0),
'C7_sq':dict(n=49,theta=t*t,theta_bar=49/(t*t),alpha=10,alpha_bar=4,chibarf=12.25,chibarf_bar=4.9),
'C7_x_Cbar7':dict(n=49,theta=7.0,theta_bar=7.0,alpha=7,alpha_bar=6,chibarf=49/6,chibarf_bar=7.0),
}
b=2/3; c=9/5
def phi(d): return d['n']*d['theta_bar']**b/d['alpha_bar']**c
vals={k:phi(d) for k,d in tab.items()}
for k,v in vals.items(): print(f'{k:12s} {v:.12f}')
print('C7 margin',t-vals['C7'])
print('Cbar7 margin',vals['Cbar7']-tb)
print('C5 margin',vals['C5']-sq5)
print('sub C5_sq excess',vals['C5_sq']-vals['C5']**2)
print('sub C7_sq excess',vals['C7_sq']-vals['C7']**2)
print('sub cross excess',vals['C7_x_Cbar7']-vals['C7']*vals['Cbar7'])
print('duality',vals['C7']*vals['Cbar7']-7)
print('Kbar margins',vals['Kbar_2']-2,vals['Kbar_3']-3,vals['Kbar_4']-4)
# K2 witness
K2=dict(n=2,theta=1,theta_bar=2,alpha=1,alpha_bar=2)
print('phi(K2)=',phi(K2),'2^{-2/15}=',2**(-2/15),'alpha(K2)=1')
P6=dict(n=6,theta=3,theta_bar=2,alpha=3,alpha_bar=2)
print('phi(P6)=',phi(P6),'alpha(P6)=3')
# poset values
poset={
'K2':(2,2,2),'P6':(6,2,2),'C5':(5,sq5,2),'C7':(7,tb,2),'Cbar7':(7,t,3),
'C9':(9,9/(9*math.cos(math.pi/9)/(1+math.cos(math.pi/9))),2),'Pet':(10,2.5,2)}
pvals={k:nn*thb**b/ab**c for k,(nn,thb,ab) in poset.items()}
print('poset',({k:round(v,5) for k,v in pvals.items()}))
rels=[('K2','P6'),('K2','C5'),('K2','C7'),('K2','Cbar7'),('K2','C9'),('K2','Pet'),('P6','C7'),('P6','C9'),('P6','Pet'),('C5','P6'),('C5','C7'),('C5','C9'),('C5','Pet'),('C7','C9'),('C7','Pet'),('Cbar7','P6'),('Cbar7','C5'),('Cbar7','C7'),('Cbar7','C9'),('Cbar7','Pet')]
print('P4 uniform violations:',[(a,bb) for a,bb in rels if pvals[a]>pvals[bb]+1e-9])
# also check alternative n=theta*theta_bar version identical on all poset? yes if theta*theta_bar=n
