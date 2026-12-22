import numpy as np, math
L=math.log(3)
rows=[(.2010158040151869,.004798711298572136),(.5101149408185712,.02992228309018658),(.5,.05),(.9,.01)]
for mu,v in rows:
 d=L-mu; y0=mu-v/d; E0=math.exp(-y0); EL=math.exp(-L)
 A=np.array([[1,y0,y0*y0],[0,1,2*y0],[1,L,L*L]]); rhs=np.array([E0,-E0,EL]); alpha,beta,gamma=np.linalg.solve(A,rhs)
 ys=np.linspace(0,L,40001); h=np.exp(-ys)-(alpha+beta*ys+gamma*ys*ys)
 G=math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))
 print("mu",mu,"v",v,"y0",y0,"alpha,beta,gamma",alpha,beta,gamma)
 print("  min_{[0,L]}(e^-y - q(y))",float(h.min()),"max(q-e)",float((-h).max()),"E[e^-Y]>=E[q]",alpha+beta*mu+gamma*(mu*mu+v),"two-point E[e^-Y]",math.exp(G-mu),"G",G)
