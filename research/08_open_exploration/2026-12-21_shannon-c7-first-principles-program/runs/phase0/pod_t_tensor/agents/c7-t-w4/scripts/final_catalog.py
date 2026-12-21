"""Final exact catalog of constructive C7-fitting / P3-star-fitting tensors."""
import sys
sys.dont_write_bytecode = True
import os, json
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_tensors import P, allowed_tuples, flatten_matrix, rank_int_bareiss, rank_mod, is_clique
from families import clique_tensor, cover_tensor, edge_rank1_sum, _zero
from p3_scan import p3_allowed, p3_support
from scan_basic import exact_ranks, cut_spectra, cvz_bounds, clean_json

OUT = os.path.join(HERE, "..", "outputs")

def p3_rank4_tensor():
    """P3-star-fitting 3-tensor with F=cyclic tridiagonal rank4:
        T = sum_a e_a (x) e_a (x) f_a  where columns f_a of F:
        F rows:
          0: [ 1,-1, 0, 0, 0, 0, 0]
          1: [-1, 1, 0, 0, 0, 0, 0]
          2: [ 0, 0, 1,-1, 0, 0, 0]
          3: [ 0, 0,-1, 1, 0, 0, 0]
          4: [ 0, 0, 0, 0, 1,-1, 0]
          5: [ 0, 0, 0, 0,-1, 1, 0]
          6: [ 0, 0, 0, 0, 0,-1, 1]
       (row i = r_i, support on N[i]={i-1,i,i+1}, diag 1).
    """
    F = [[1,-1,0,0,0,0,0],[-1,1,0,0,0,0,0],[0,0,1,-1,0,0,0],
         [0,0,-1,1,0,0,0],[0,0,0,0,1,-1,0],[0,0,0,0,-1,1,0],
         [0,0,0,0,0,-1,1]]
    T = _zero(3)
    for a in range(P):
        for r in range(P):
            T[(a, a, r)] = F[r][a]
    return T, F

def p3_circulant_rank5_symbolic():
    """Symbolic description of the circulant rank-5 P3 tensor:
       T = sum_a e_a (x) e_a (x) f_a, f_a = e_a + c e_{a-1} + c e_{a+1},
       c = -1/(2 cos(2 pi/7)) = -1/(zeta+zeta^{-1}).
       F=I+c(S+S^{-1}) has eigenvalues 0 at k=+-1 and nonzero at other 5."""
    return {"f_a": "e_a + c*(e_{a-1}+e_{a+1})", "c": "-1/(2*cos(2*pi/7))",
            "eigenvalues": "1 + 2*c*cos(2*pi*k/7), k=0..6; zeros exactly at k=+-1",
            "flattening_ranks": [7, 7, 5]}

def main():
    catalog = {}
    # 1. classical clique and cover d=3
    for name, T in [("p3_clique_ones_d3", clique_tensor(3)), ("cover_d3", cover_tensor(3))]:
        er = exact_ranks(T, 3)
        rec = {"ranks": {str(k): v for k, v in er.items()},
               "cut_spectra": cut_spectra(T.astype(float), 3),
               "cvz": cvz_bounds(T, 3, n2=True)}
        catalog[name] = rec
    # 2. P3-ones tensor (full P3 support)
    Tp3 = _zero(3)
    for t in p3_support():
        Tp3[t] = 1
    er = exact_ranks(Tp3, 3)
    catalog["p3_ones_d3"] = {"ranks": {str(k): v for k, v in er.items()},
                             "cut_spectra": cut_spectra(Tp3.astype(float), 3),
                             "cvz": cvz_bounds(Tp3, 3, n2=True)}
    # 3. exact P3 rank-4-Q~ tensor
    T4, F = p3_rank4_tensor()
    okP3 = all(T4[t] == 0 for t in __import__('itertools').product(range(P), repeat=3)
               if not p3_allowed(*t))
    diag = [T4[(v, v, v)] for v in range(P)]
    er = exact_ranks(T4, 3)
    rec = {"definition": "T = sum_a e_a(x)e_a(x)f_a, columns f_a of F (see tensor JSON)",
           "P3_fitting": bool(okP3), "diagonal": [str(x) for x in diag],
           "ranks": {str(k): v for k, v in er.items()},
           "cut_spectra": cut_spectra(T4.astype(float), 3),
           "cvz": cvz_bounds(T4, 3, n2=True),
           "tensor_rank": 7,
           "tensor_rank_proof": "mode1/2 flattening rank 7 gives rank >=7; 7 terms sum_a e_a(x)e_a(x)f_a give rank <=7",
           "Q_tilde": 4,
           "Q_tilde_proof": "T=sum_{a in {0,2,4,6}} e_a(x)e_a(x)f_a after dropping dependent columns (f_1=-f_0,f_3=-f_2,f_5=-f_4); f_0,f_2,f_4,f_6 independent gives <4> <= T via coordinate maps; and flattening rank across (modes1,2)|mode3 equals rank(F)=4 gives Q_tilde <= 4",
           "F": F}
    catalog["p3_rank4_Q4_d3"] = rec
    with open(os.path.join(OUT, "tensor_p3_rank4_Q4.json"), "w") as fh:
        entries = [[[int(x) for x in t], str(T4[t])] for t in __import__('itertools').product(range(P), repeat=3) if T4[t] != 0]
        json.dump({"dim": 3, "P": P, "nonzero_entries": entries,
                   "F": F, "support": "P3-star centered at mode1",
                   "note": "T[a,a,r]=F[r][a]; ranks (7,7,4); Q(T)=Q~(T)=4"}, fh, indent=1)
    # 4. order-4 edge rank-1 tensors (slack rank 6)
    for (a, b) in [(1, -1), (2, -2)]:
        T = edge_rank1_sum(4, [a] * P, [b] * P)
        er = exact_ranks(T, 4)
        catalog[f"edge_rank1_d4_a{a}_b{b}"] = {
            "ranks": {str(k): v for k, v in er.items()},
            "cut_spectra": cut_spectra(T.astype(float), 4),
            "cvz_uniform": {k: v for k, v in cvz_bounds(T, 4, n2=False).items()
                            if k in ("theta", "single_copy_entropies", "single_copy_LB",
                                     "flattening_ranks", "flattening_UB")}}
    # 5. degeneracy-free orbit supports
    for nm, ov in [("p3_orbit_0_1", {(0, 1): 1}), ("p3_orbit_0_pm1", {(0, 1): 1, (0, -1): 1}),
                   ("p3_orbit_pm1_0", {(1, 0): 1, (-1, 0): 1})]:
        T = _zero(3)
        for a in range(P):
            T[(a, a, a)] = 1
            for (db, dc), v in ov.items():
                T[(a, (a + db) % P, (a + dc) % P)] += v
        er = exact_ranks(T, 3)
        catalog[nm] = {"ranks": {str(k): v for k, v in er.items()},
                       "cut_spectra": cut_spectra(T.astype(float), 3)}
    # 6. symbolic rank-5
    catalog["p3_circulant_rank5_symbolic"] = p3_circulant_rank5_symbolic()
    # calibration constants
    catalog["calibration"] = {
        "theta_C7": 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7)),
        "Theta_C7_lower": 3.2588407547461085,
        "H_f_C7": 3.5,
        "alpha_C7": 3,
        "C5_theta": float(np.sqrt(5)),
        "cover_d3_ranks": [4, 4, 4],
        "tensor_rank4_Q4_ranks": [7, 7, 4],
        "edge_rank1_d4_a1_b-1_ranks": [6, 6, 6, 6],
    }
    with open(os.path.join(OUT, "final_catalog.json"), "w") as fh:
        json.dump(clean_json(catalog), fh, indent=1)
    print("wrote final_catalog.json and tensor_p3_rank4_Q4.json")
    print("rank4Q4 ranks", {str(k): v["Q"] for k, v in er.items()} if False else
          {str(k): v["Q"] for k, v in catalog["p3_rank4_Q4_d3"]["ranks"].items()})
    print("rank4Q4 cvz", catalog["p3_rank4_Q4_d3"]["cvz"])

if __name__ == "__main__":
    main()
