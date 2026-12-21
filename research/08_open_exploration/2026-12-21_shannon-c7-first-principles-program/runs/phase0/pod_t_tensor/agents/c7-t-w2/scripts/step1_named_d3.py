import sys, os, json, itertools, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lib_exact as L

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")

def ranks_summary(T, d=3):
    rec = {}
    for S in L.cut_subsets(d):
        M = L.flatten(T, S, d)
        rec[L.cut_name(S, d)] = L.rank_all_fields(M)
    return rec

def main():
    t0 = time.time()
    tensors = {
        "diag_<7>": L.tensor_diag(3),
        "T_clique_allones": L.tensor_clique(3),
        "T_clique_cover_s6": L.tensor_clique_cover(3, singleton=6),
        "T_edge_sum": L.tensor_edge_sum(3),
        "T_cover_scaled_diag": None,
    }
    # normalized clique cover (diagonal already 1), normalized edge sum (diag 2 -> divide by 2)
    T = L.tensor_edge_sum(3)
    Tn = np.array(T, dtype=object)
    for t in L.allowed_tuples(3):
        Tn[t] = L.Fraction(int(T[t]), 2)
    tensors["T_edge_sum_norm"] = Tn
    print("=== d=3 named tensors ===")
    out = {}
    for name, T in tensors.items():
        if T is None:
            continue
        ok, bd, bz = L.validate_fitting(T, 3)
        rs = ranks_summary(T)
        ent = L.flattening_entropies(T, 3)
        out[name] = {"fits": ok, "bad_diag": bd, "bad_zero": bz,
                     "flattening": rs, "entropy_bits": ent}
        # compact print
        print(name, "fits=", ok)
        for c, r in rs.items():
            print("   ", c, r)
        print("    entropies:", {k: round(v, 6) for k, v in ent.items()})
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "step1_named_d3.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("elapsed", time.time() - t0)

if __name__ == "__main__":
    main()
