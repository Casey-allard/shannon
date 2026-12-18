
import numpy as np, math
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
thlo=3.2588407547461085
dlo=math.log(th/thlo)
L2=0.19403410576928726; chi2=1.862564
print("u1",u1,"th",th,"dlo",dlo)
print("ratio", th/thlo)
sc=u1*math.exp(dlo/L2)
print("sc needed if Lambda>=L2 to sc:",sc)
print("ln(0.61/u1)",math.log(0.61/u1), "*L2=",math.log(0.61/u1)*L2)
print("ln(0.60/u1)",math.log(0.60/u1), "*L2=",math.log(0.60/u1)*L2)
a=L2/chi2
t=np.linspace(0,a,200001)
integ=np.trapz((L2-chi2*t)/(u1+t),t)
print("a",a,"s at a",u1+a,"quadratic-branch integral",integ)
print("budget if <= a", integ-dlo)
# also if flat to 0.61 vs delta_lo
print("freeze onset to exhaust exactly:",sc)
# total delta_n for n=2 etc
print("delta2",math.log(th/math.sqrt(10)))
