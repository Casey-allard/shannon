import importlib.util, json, numpy as np, os, time
spec = importlib.util.spec_from_file_location("npa2", "../../../../../../../2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py")
t0=time.time()
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
print("import time", time.time()-t0)
with open("outputs/baseline_m11_x_p0.0005.json") as f: X=np.array(json.load(f)["x_vector"])
par=mod.build_parameterization(11)
print("npar",par["npar"])
M=mod.build_full_M2(11,par,X); L=mod.build_full_L(11,par,X)
evM=np.linalg.eigvalsh(M); evL=np.linalg.eigvalsh(L)
print("M eig min/max",evM[0],evM[-1],"L",evL[0],evL[-1])
print("M eigs sorted ascending[:5]",evM[:5])
print("M eigs descending[:15]",evM[::-1][:15])
for thr in [1e-14,1e-13,1e-12,1e-11,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4]:
    print("rank M thr",thr,int((evM>thr).sum()), "rank L", int((evL>thr).sum()))
print("svals L top descending",evL[::-1][:15])
# moments: p, S, purity
p=X[par["idx_p"]]; S=sum(mod.ORBIT_COUNTS[d]*X[par["idx_a"][d]] for d in range(mod.N_ORBITS))
print("p",p,"S",S,"S/p",S/p,"49p",49*p,"49p^2",49*p*p,"p/S",p/S,"d_eff=1/(S/p)",1/(S/p))
print("N*S? tau(H^2)=",S*49, "Tr H^2 = S/p", S/p)
print("rank M2 theory <= d^2: with d=1/(49p):",1/(49*p)**2)
# symmetry-reduced block eigs
blocks=mod.build_localizing_blocks(11,par); mblocks=mod.build_m_blocks(11,par)
for b in blocks+mblocks:
    B=b["const"]+np.tensordot(b["coef"],X,axes=([2],[0]))
    ev=np.linalg.eigvalsh(B)
    print(b["name"],b["sector"],b["size"],"mineig %.3e maxeig %.3e"%(ev[0],ev[-1]))
