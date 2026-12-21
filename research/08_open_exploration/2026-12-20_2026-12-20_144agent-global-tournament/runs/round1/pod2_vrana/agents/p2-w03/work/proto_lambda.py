import math, itertools, json, sys, time
import numpy as np
from scipy.optimize import linprog
import gutil as gl

theta7 = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
theta = {
 'Kbar_2':2.0,'Kbar_3':3.0,'Kbar_4':4.0,
 'C5':math.sqrt(5.0),'C7':theta7,'Cbar7':7/theta7,
 'C5_sq':5.0,'C7_sq':theta7**2,'C7_x_Cbar7':7.0}
n = {'Kbar_2':2,'Kbar_3':3,'Kbar_4':4,'C5':5,'C7':7,'Cbar7':7,'C5_sq':25,'C7_sq':49,'C7_x_Cbar7':49}
alpha = {'Kbar_2':2,'Kbar_3':3,'Kbar_4':4,'C5':2,'C7':3,'Cbar7':2,'C5_sq':5,'C7_sq':10,'C7_x_Cbar7':7}
lam = 0.0395267644
vals={}
for k in theta:
    ph = theta[k]**(1-2*lam) * n[k]**lam
    vals[k]=max(alpha[k],ph)
    print(k, 'theta=',theta[k], 'phi_lambda=',ph, 'phi=max=',vals[k], 'c=',1/vals[k])
# gate checks
print('C5^2 <= C5^2:', vals['C5_sq'], vals['C5']**2)
print('C7_sq <= C7^2:', vals['C7_sq'], vals['C7']**2)
print('C7xCbar <= prod:', vals['C7_x_Cbar7'], vals['C7']*vals['Cbar7'])
print('C7<theta7', vals['C7']<theta7, 'margin', theta7-vals['C7'])
print('Cbar7>7/theta7', vals['Cbar7']>7/theta7, 'margin', vals['Cbar7']-7/theta7)
print('product', vals['C7']*vals['Cbar7'])
print('C5>=sqrt5', vals['C5']>=math.sqrt(5))
print('c(C7)',1/vals['C7'],'target (0.301417,0.306858]')
print('c(Cbar7)',1/vals['Cbar7'],'target (0.4655,0.473952)')
