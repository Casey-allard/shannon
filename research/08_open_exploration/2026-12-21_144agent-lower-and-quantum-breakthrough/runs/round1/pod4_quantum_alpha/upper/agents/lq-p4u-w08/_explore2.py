import importlib.util, json, numpy as np, time, warnings
spec = importlib.util.spec_from_file_location("npa2", "../../../../../../../2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py")
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
cfgs=[(16,False),(4,False),(8,False),(4,True)]
for d,uni in cfgs:
    p0=1.0/(49*d); S0=49*p0*p0
    par=mod.build_parameterization(11); blocks=mod.build_localizing_blocks(11,par); mb=mod.build_m_blocks(11,par); E,rank=mod.build_sum_constraints(11,par)
    extra=None
    if uni:
        row=np.zeros(392)
        for k in range(mod.N_ORBITS): row[par["idx_a"][k]]=mod.ORBIT_COUNTS[k]
        extra=np.array([row])
        # S_a = N p0^2: want S_a - 49*p0^2 =0; extra rows are homogeneous z@row ==0, so S_a can't equal nonzero.
    # build manual constraints
    import cvxpy as cp
    x=cp.Variable(392); cons=[]
    for blk in blocks+mb:
        C=blk["coef"]; b=blk["size"]
        A=C.reshape((b*b,392),order="F")
        expr=cp.reshape(A@x,(b,b),order="F")
        if np.max(np.abs(blk["const"]))>0: expr=expr+cp.Constant(blk["const"])
        cons.append(0.5*(expr+expr.H)>>0)
    for k in mod.CLOSED_ORBITS: cons.append(x[par["idx_b"][k]]==0.0)
    cons.append(E@x==0.0)
    cons.append(x[par["idx_p"]]==p0)
    cons.append(x[par["idx_p"]]>=0); cons.append(mod.N*x[par["idx_p"]]<=1)
    Sa=sum(mod.ORBIT_COUNTS[k]*x[par["idx_a"][k]] for k in range(mod.N_ORBITS))
    Sb=sum(mod.ORBIT_COUNTS[k]*x[par["idx_b"][k]] for k in range(mod.N_ORBITS))
    cons.append(Sa==Sb); cons.append(Sa<=x[par["idx_p"]])
    cons.append(x[par["idx_a"][0]]<=Sa)
    for k in range(mod.N_ORBITS):
        cons.append(x[par["idx_a"][k]]<=Sa); cons.append(x[par["idx_b"][k]]<=Sa)
        cons.append(x[par["idx_a"][k]]>=0); cons.append(x[par["idx_b"][k]]>=0)
    if uni: cons.append(Sa==49*p0*p0)
    prob=cp.Problem(cp.Minimize(0.0),cons)
    t0=time.time()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try: prob.solve(solver=cp.SCS, eps_abs=1e-8, eps_rel=1e-8, max_iters=100000)
        except Exception as e: print("EXC",e)
    dt=time.time()-t0
    xv=np.asarray(x.value) if x.value is not None else None
    print("d=%d uni=%s p=%.6f status=%s time=%.2fs"%(d,uni,p0,prob.status,dt))
    if xv is not None:
        mine=1e9; nam=""
        for blk in blocks+mb:
            B=blk["const"]+np.tensordot(blk["coef"],xv,axes=([2],[0]))
            ev=np.linalg.eigvalsh(B)[0]
            if ev<mine: mine=ev; nam=blk["name"]+blk["sector"]
        Sv=sum(mod.ORBIT_COUNTS[k]*xv[par["idx_a"][k]] for k in range(mod.N_ORBITS))
        print("   mineig %.3e (%s) S=%.6e S/p=%.5f eqres=%.2e"%(mine,nam,Sv,Sv/p0,np.max(np.abs(E@xv))))
