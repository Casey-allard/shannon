import numpy as np
w=np.exp(2j*np.pi/7)
for n in [[15,8,1,0,0,1,8],[15,8,1,0,0,2,7],[14,9,1,0,0,1,8],[15,8,0,1,0,1,8]]:
    z=sum(n[a]*w**a for a in range(7))
    print(n, 'sum', sum(n), 'bias', abs(z)/33)
# also check bias of level marginal of CLARABEL sol (rounded to 33)
p=np.array([0.44616,0.257,0.01672,0.0032,0.0032,0.01672,0.25701])
print('33p', np.round(p*33,2))