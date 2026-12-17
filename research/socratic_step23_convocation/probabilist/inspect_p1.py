import numpy as np, json
p1=np.load('q1_p1.npy'); p2=np.load('p2star.npy')
print(np.round(p1,6)); print('support', np.where(p1>1e-9)[0].tolist())
print('sum',p1.sum(),'H',-(p1[p1>0]*np.log(p1[p1>0])).sum())
out={'Lambda1':0.23411318061389405,'Lambda2':0.19403410576928726,'Lambda3_product':0.2073937674792154,'Q1':0.6159570567398086,'Q2':0.7005205486075209,'Q3product':0.6723327179849976}
open('summary.json','w').write(json.dumps(out,indent=1))
print('written')