#!/opt/homebrew/opt/python@3.15/bin/python3
# Corrected strong-product orbit counts: H complete, G k<=2 (+G k=3 indep known 406).
# Full G k=3/4 omitted (slow); see README.
import itertools, json, sys, time
sys.path.insert(0, '.')
import symmetry_counts as sc
B3 = sc.signed_perms()
S3 = [(pi, (1,) * sc.D) for pi in itertools.permutations(range(sc.D))]
H = sc.affine_elements(S3)
G = sc.affine_elements(B3)
out = {"graph": "C7^{boxtimes 3} strong product; N=343; degree 26; E=4459",
       "identity_independent_counts": {str(k): v for k,v in sc.ID_COUNTS.items()},
       "identity_detail": sc.GRAPHLETS,
       "groups": {"B3": 48, "S3": 6, "H_Z7^3_rtimes_S3": 2058, "G_D7_wr_S3": 16464},
       "orbits": {}}
t0=time.time()
out["orbits"]["Z7^3_rtimes_S3"] = {}
for k in range(1, 5):
    a = sc.burnside(H, k, independent=False)
    b = sc.burnside(H, k, independent=True)
    out["orbits"]["Z7^3_rtimes_S3"][str(k)] = {"all_k_subsets": a, "independent_k_subsets": b}
    print(f"H k={k}: all={a} indep={b}  ({time.time()-t0:.1f}s)", flush=True)
out["orbits"]["D7_wr_S3"] = {}
for k in (1, 2):
    a = sc.burnside(G, k, independent=False)
    b = sc.burnside(G, k, independent=True)
    out["orbits"]["D7_wr_S3"][str(k)] = {"all_k_subsets": a, "independent_k_subsets": b}
    print(f"G k={k}: all={a} indep={b}  ({time.time()-t0:.1f}s)", flush=True)
# G k=3 independent is calibrated exactly by theta_3 variable count 406 (w05/exp130)
out["orbits"]["D7_wr_S3"]["3"] = {"all_k_subsets": None, "independent_k_subsets": 406,
    "note": "independent=406 exact via r2_p3_w05 calibration; our corrected run not completed"}
out["orbits"]["D7_wr_S3"]["4"] = {"all_k_subsets": None, "independent_k_subsets": None,
    "note": "not computed (worker freeze)"}
json.dump(out, open('symmetry_counts_corrected.json','w'), indent=2)
print("wrote symmetry_counts_corrected.json", flush=True)
