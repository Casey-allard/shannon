import sys, os, math, numpy as np
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "shared")))
import graphlib as gl
import explore4 as e4
G = gl.gate_graphs()
th = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); thb=7/th; lb=3.258840066218353
for t in [0.552,0.555,0.556,0.558,0.56,0.562,0.565,0.57,0.58,0.59,0.6]:
    vals={}
    for k in ["C5","C7","Cbar7","C5_sq","C7_sq","C7_x_Cbar7"]:
        A=G[k].astype(float); n=A.shape[0]; M=np.eye(n)+t*A
        q,_=e4.q_min(M,n_starts=32,iters=3500,seed=3)
        vals[k]=1/q
    print(f"t={t:.4f} C5={vals['C5']:.8f} C7={vals['C7']:.10f} Cbar7={vals['Cbar7']:.8f} prod={vals['C7']*vals['Cbar7']:.6f} C5sq={vals['C5_sq']:.6f} C7sq={vals['C7_sq']:.6f} C7xCb={vals['C7_x_Cbar7']:.6f}", flush=True)
    ok = (vals['C7']>=lb and vals['C7']<th and vals['C5']>=math.sqrt(5) and vals['Cbar7']>thb and vals['C7']*vals['Cbar7']>=7 and vals['C5_sq']<=vals['C5']**2 and vals['C7_sq']<=vals['C7']**2 and vals['C7_x_Cbar7']<=vals['C7']*vals['Cbar7'])
    print("   ok=",ok, "C5sq-excess=", vals['C5_sq']-vals['C5']**2, "C7sq-excess=", vals['C7_sq']-vals['C7']**2, "prod-excess=", vals['C7_x_Cbar7']-vals['C7']*vals['Cbar7'])
