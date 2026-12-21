"""HiGHS on first5 mask bits=15867 with PARTIAL warm start (only the 363
fiber variables fixed to 1).  This is the configuration that produced the
exact Optimal proof (primal=dual=363).  Prints a machine-readable JSON result.
"""
import json, sys, time, collections
import numpy as np
from pathlib import Path
import highspy
HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "scripts"))
from local_milp import build_edges

def main():
    with open(HERE / "outputs" / "fiber_struct_first5.json") as fh:
        S = json.load(fh)
    classes = [[tuple(y) for y in cl] for cl in S["classes"]]
    allowed_hex = S["allowed_hex"]; cls = S["cls"]
    groups = collections.defaultdict(list)
    for k, v in allowed_hex.items(): groups[int(v, 16)].append(k)
    m, cs = sorted(groups.items(), key=lambda kv: -kv[0].bit_count())[0]
    fib = classes[cls[cs[0].strip("()").replace(" ", ", ") if False else cs[0]]] if False else classes[cls[cs[0]]]
    allowed = np.zeros(16807, dtype=bool); mm = m
    while mm:
        b = mm & -mm; allowed[b.bit_length()-1] = True; mm ^= b
    n = int(allowed.sum()); t0 = time.time()
    allowed_idx, eu, ev = build_edges(allowed); ne = len(eu)
    print("n", n, "edges", ne, "build", round(time.time()-t0,1), flush=True)
    h = highspy.Highs()
    h.setOptionValue("output_flag", True)
    h.setOptionValue("time_limit", 90.0)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("random_seed", 1)
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColsCost(n, np.arange(n, dtype=np.int32), -np.ones(n))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.full(n, highspy.HighsVarType.kInteger, dtype=np.uint8))
    starts = 2*np.arange(ne, dtype=np.int32)
    indices = np.empty(2*ne, dtype=np.int32); indices[0::2]=eu; indices[1::2]=ev
    h.addRows(ne, np.full(ne,-np.inf), np.ones(ne), 2*ne, starts, indices, np.ones(2*ne))
    enc = lambda y: ((((y[0]*7+y[1])*7+y[2])*7+y[3])*7+y[4])
    fib_idx = np.array([enc(y) for y in fib], dtype=np.int64)
    pos = np.searchsorted(allowed_idx, fib_idx)
    assert np.all(allowed_idx[pos] == fib_idx)
    h.setSolution(len(fib_idx), pos.astype(np.int32), np.ones(len(fib_idx)))
    h.run()
    info = h.getInfo(); sol = np.array(h.getSolution().col_value)
    sel = np.flatnonzero(sol > 0.5)
    out = {"allowed_bits": n, "edges": int(ne), "status": str(h.getModelStatus()),
           "objective": float(h.getObjectiveValue()), "incumbent_size": int(len(sel)),
           "mip_dual_bound": float(info.mip_dual_bound), "mip_gap": float(info.mip_gap),
           "elapsed_s": round(time.time()-t0,2)}
    print("RESULTJSON " + json.dumps(out), flush=True)
    (HERE / "outputs" / "local_highs_mask0_result.json").write_text(json.dumps(out, indent=1))
main()
