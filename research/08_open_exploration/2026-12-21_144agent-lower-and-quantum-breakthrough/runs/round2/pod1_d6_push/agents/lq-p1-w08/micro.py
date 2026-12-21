import time, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
N = 7 ** 6
p = HERE / "tmp" / "nbr_d6.npy"
t0 = time.time()
nbr_mm = np.load(p, mmap_mode="r")
print("mmap load", time.time() - t0)
t0 = time.time()
nbr = np.load(p)
print("RAM load", time.time() - t0, nbr.nbytes / 1e6)
data = json.loads((HERE.parents[1] / "START_d6_M1120.json").read_text())
pts = np.array(sorted(data["points"]), dtype=np.int64)
flat = pts @ (7 ** np.arange(6, dtype=np.int64))
occ = np.zeros(N, dtype=bool); occ[flat] = True
F = np.zeros(N, dtype=np.int16)
# fake F values
F[:] = 1
rng = np.random.default_rng(0)
ps = rng.integers(0, N, size=2000)


def bench(name, fn, reps=2000):
    t0 = time.time()
    for i in range(reps):
        fn(i)
    print(f"{name}: {(time.time()-t0)/reps*1e6:.1f} us")


A = np.zeros(N, dtype=bool); A[flat] = True
bench("RAM nbr[p] copy", lambda i: np.asarray(nbr[ps[i % 2000]]))
bench("mmap nbr[p] copy", lambda i: np.asarray(nbr_mm[ps[i % 2000]]))
idx_arr = [np.asarray(nbr[int(ps[i % 2000])]) for i in range(2000)]
bench("RAM F[idx]-=1", lambda i: F.__isub__(1) if False else F.__setitem__(idx_arr[i], F[idx_arr[i]] - 1))
bench("RAM F[idx]+=1", lambda i: F.__setitem__(idx_arr[i], F[idx_arr[i]] + 1))
bench("RAM isZ[idx]=False", lambda i: A.__setitem__(idx_arr[i], False))
bench("RAM isZ[idx]=True", lambda i: A.__setitem__(idx_arr[i], True))
bench("RAM isZ[idx].sum", lambda i: int(A[idx_arr[i]].sum()))
F2 = np.zeros(N, dtype=np.int16)
bench("flat scan F==0 & ~occ", lambda i: np.flatnonzero((F2 == 0) & (~occ)))
bench("flat scan F<=9 & ~occ", lambda i: np.flatnonzero((F2 <= 9) & (F2 >= 1) & (~occ)))
R = flat[:20]
bench("np.isin(1120,20)", lambda i: np.isin(flat, R))
bench("rng.choice(pts,20)", lambda i: rng.choice(flat, size=20, replace=False))
bench("rng.choice(M,20)", lambda i: rng.choice(len(flat), size=20, replace=False))
# fancy update correctness-style with RAM
bench("RAM F[nbr[p]]-=1", lambda i: F.__isub__(0) if False else F.__setitem__(np.asarray(nbr[int(ps[i % 2000])]), F[np.asarray(nbr[int(ps[i % 2000])])] - 1))
