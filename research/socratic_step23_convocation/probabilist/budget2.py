
import numpy as np, math
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
thlo=3.2588407547461085
dlo=math.log(th/thlo)
L2=0.19403410576928726; chi2=1.862564
a=L2/chi2
t=np.linspace(0,a,200001)
integ=np.sum((L2-chi2*t)/(u1+t))* (t[1]-t[0])
print("a",a,"s at a",u1+a,"quad-branch integral",integ, "minus dlo", integ-dlo)
# solve for chi where integral == dlo
from scipy.optimize import brentq
for chi in [1.86,2.0,2.5,3.0,4.0]:
    a2=L2/chi; tt=np.linspace(0,a2,200001); I=np.sum((L2-chi*tt)/(u1+tt))*(tt[1]-tt[0]); print(chi,I)
print("chi giving dlo:", brentq(lambda c: np.sum((L2-c*np.linspace(0,L2/c,200001))/(u1+np.linspace(0,L2/c,200001)))*(L2/c)/200000 - dlo, 1.5, 20))
