#!/usr/bin/env python3
"""Phase-4 w3: screen all hard P3 (16 records) and hard 77 (15 without coord/block cert)
candidates plus O34_allones: exact ranks, coordinate certificate, FAST block-ansatz
A=B exact certificate (float-filtered), numeric D4 solution and maps-only Jacobian
rank. Writes incrementally to outputs/p4_screen_all.json."""
import sys, os, json, time, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p5_lib as L
from p1_block_ansatz import PARTS, block_ansatz, solve_linear_exact

HERE = Path(__file__).resolve().parent.parent
RUNS = HERE.parents[3]
W4 = RUNS / "phase2" / "pod_t_tensor" / "agents" / "c7-t-w4" / "outputs"
INV = json.loads((RUNS / "phase1" / "pod_t_tensor" / "agents" / "c7-t-w2" / "outputs" / "phase1_invariants.json").read_text())
p3 = json.loads((W4 / "escape_search_p3.json").read_text())
e77 = json.loads((W4 / "escape77_milp.json").read_text())

def tensor_from_O(O, mask):
    T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for u in range(7):
        T[u][u][u] = Fraction(1)
    for (u,a,b) in O:
        if not mask[u][a][b]:
            raise ValueError(f"entry {(u,a,b)} outside mask")
        T[u][a][b] = Fraction(1)
    return T

def coord_cert(T):
    for W in itertools.combinations(range(7), 4):
        ok = True
        for i,u in enumerate(W):
            for j,a in enumerate(W):
                for k,b in enumerate(W):
                    if i==j==k:
                        if T[u][a][b]==0: ok=False; break
                    elif T[u][a][b]!=0: ok=False; break
                if not ok: break
            if not ok: break
        if ok: return W
    return None

def block_ansatz_fast(T, tol=1e-9):
    """Float-filters all 350 A=B block partitions, then solves exact over Q for any
    partition whose 64x28 linear system has small residual. Returns exact maps or None."""
    for blocks in PARTS:
        bof = {}
        for i, bk in enumerate(blocks):
            for u in bk: bof[u] = i
        D = np.zeros((7,4,4), dtype=float)
        for u in range(7):
            for a in range(7):
                for b in range(7):
                    t = T[u][a][b]
                    if t: D[b, bof[u], bof[a]] += float(t)
        A = np.zeros((64,28)); rhs = np.zeros(64)
        row = 0
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    for b in range(7):
                        A[row, k*7+b] = D[b,i,j]
                    rhs[row] = 1.0 if i==j==k else 0.0
                    row += 1
        sol, res, rank, sv = np.linalg.lstsq(A, rhs, rcond=None)
        if rank < 28: continue
        if np.linalg.norm(A @ sol - rhs) > tol * max(1.0, np.linalg.norm(rhs)):
            continue
        # exact solve over Q
        Dq = [[[Fraction(0) for _ in range(4)] for _ in range(4)] for _ in range(7)]
        for u in range(7):
            for a in range(7):
                for b in range(7):
                    t = T[u][a][b]
                    if t: Dq[b][bof[u]][bof[a]] += t
        Aeq = []; rhsq = []
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    r = [Fraction(0)]*28
                    for b in range(7): r[k*7+b] += Dq[b][i][j]
                    Aeq.append(r); rhsq.append(Fraction(1) if i==j==k else Fraction(0))
        solq = solve_linear_exact(Aeq, rhsq)
        if solq is None: continue
        As = [[Fraction(1) if bof[u]==i else Fraction(0) for u in range(7)] for i in range(4)]
        Bs = [row[:] for row in As]
        Cs = [[solq[k*7+b] for b in range(7)] for k in range(4)]
        ok,_ = L.verify_D4_exact(T,As,Bs,Cs)
        if ok:
            return blocks, (As,Bs,Cs)
    return None

cands = []
# O34 allones
for fam in ['357','367','567']:
    O = [tuple(t) for t in INV[fam]['O34']]
    cands.append((f"O34_allones_{fam}", O, L.mask_77({'357':'S357','367':'S367','567':'S567'}[fam]), 'O34'))
# P3 records
seen=set()
for i,r in enumerate(p3["rank_drop_records"]):
    key=tuple(sorted(map(tuple,r["O"])))
    if key in seen: continue
    seen.add(key)
    cands.append((f"P3rec{i}_rank{tuple(r['ranks_tuple'])}", [tuple(t) for t in r["O"]], L.p3_mask(), 'P3'))
# hard 77
for i,s in enumerate(e77["supports"]):
    if s.get("coord_cert") or s.get("block_cert_blocks") is not None: continue
    # find family mask
    mask=None
    for famm in ["S357","S367","S567"]:
        m=L.mask_77(famm)
        if all(m[int(u)][int(a)][int(b)] for (u,a,b) in s["O"]): mask=m; break
    if mask is None: raise RuntimeError("no family for "+str(i))
    cands.append((f"E77_{i}_rank{tuple(s['ranks_tuple'])}_sz{s['size']}", [tuple(t) for t in s["O"]], mask, '77'))

out={"meta":{"agent":"c7-t-w3","phase":4,"task":"task-69",
             "note":"Float lsrt used only as filter; exact certificates verified over Q. Numeric residuals/ranks are diagnostic only."},
     "candidates":{}}
t0=time.time()
for name, O, mask, kind in cands:
    rec={"kind":kind,"support_size":len(O)+7,"offdiag":len(O)}
    t=time.time()
    T=tensor_from_O(O,mask); Tn=np.asarray(L.T_to_numpy(T))
    ranks=L.flattening_ranks(T); rec["ranks_Q"]=ranks
    th=[Fraction(1,3)]*3
    up=L.power_product_bounds(ranks,th)[:2]
    pur=L.purity_bounds_S(T); lo,hi=L.certified_F_lower_from_purities(th,[p[0] for p in pur])
    rec["F_uniform_purity_lower"]=[float(lo),float(hi)]; rec["F_uniform_upper"]=[float(up[0]),float(up[1])]
    W=coord_cert(T)
    rec["coord_W"]=list(W) if W else None
    rec["exact_Q_ge_4"]=False; rec["method"]=None
    if W is not None:
        rec["exact_Q_ge_4"]=True; rec["method"]="coordinate"; rec["meta"]={"W":list(W)}
    else:
        ba=block_ansatz_fast(T)
        if ba is not None:
            blocks,maps=ba
            rec["exact_Q_ge_4"]=True; rec["method"]="block_ansatz_A_eq_B"; rec["meta"]={"blocks":blocks}
            rec["maps_rational"]=[[[str(x) for x in row] for row in M] for M in maps]
    if not rec["exact_Q_ge_4"]:
        rn,x=L.find_D4_numeric(T,restarts=2,seed=21,max_nfev=150)
        rec["D4_numeric_residual"]=rn
        if x is not None:
            J=L.jacobian_d4(x,Tn)
            sv=np.linalg.svd(J,compute_uv=False)
            rec["maps_only_jacobian_rank_float"]=int((sv>1e-7).sum())
            rec["jacobian_smallest_sv"]=float(sv[-1]) if len(sv) else None
            rec["maps_only_jacobian_rank_64"]=bool((sv>1e-7).sum()==64)
    rec["seconds"]=round(time.time()-t,2)
    out["candidates"][name]=rec
    with open(HERE/"outputs"/"p4_screen_all.json","w") as f: json.dump(out,f,indent=1)
    print(name,"ranks",ranks,"exactQ4",rec["exact_Q_ge_4"],rec["method"],"numres",rec.get("D4_numeric_residual"),"Jrank",rec.get("maps_only_jacobian_rank_float"),flush=True)
out["elapsed_s"]=round(time.time()-t0,2)
print("WRITTEN",len(out["candidates"]),"elapsed",out["elapsed_s"])
