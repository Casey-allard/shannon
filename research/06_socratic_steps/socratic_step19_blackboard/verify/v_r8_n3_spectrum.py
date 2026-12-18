"""Fourier spectrum (by frequency type) of the pair functions from v_r8_n3_pair_stats.py: all 33-codes vs Las2 signed optimum.
Ahat(t) = A(0) + sum_{D!=0} a(D) w^{t.D}, A(0) = E[N].  Frequency classes follow stage26 (face Z*), stage20 (R, Omega), Lemma C1 (V^Gal)."""
import itertools, math, collections, numpy as np
def typ(v): return tuple(sorted(min(x % 7, 7 - x % 7) for x in v))
codes = {(0,0,2):5.15405,(0,0,3):0.10319,(0,1,2):4.70346,(0,1,3):2.31921,(0,2,2):1.75741,(0,2,3):2.71560,(0,3,3):5.32102,(1,1,2):5.76222,(1,1,3):4.70684,(1,2,2):2.21136,(1,2,3):2.95990,(1,3,3):1.95001,(2,2,2):2.49844,(2,2,3):2.94943,(2,3,3):4.42454,(3,3,3):1.95355}
las = {(0,0,2):4.26077,(0,0,3):0.05182,(0,1,2):5.48816,(0,1,3):2.46324,(0,2,2):1.29290,(0,2,3):3.08895,(0,3,3):5.98511,(1,1,2):6.49908,(1,1,3):5.12233,(1,2,2):1.89956,(1,2,3):3.06199,(1,3,3):1.88127,(2,2,2):3.13303,(2,2,3):3.23278,(2,3,3):4.93641,(3,3,3):1.79664}
th = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); qq = 1/(2*math.cos(math.pi/7))
lam = [1 + 2*qq*math.cos(2*math.pi*k/7) for k in range(4)]
Vs = list(itertools.product(range(7), repeat=3))
def spec(a, N):
    A = np.zeros((7,7,7))
    for v in Vs: A[v] = N if v == (0,0,0) else a.get(typ(v), 0.0)
    return np.real(np.fft.fftn(A))
out = {}
for name, a, N in (("codes", codes, 33.0), ("Las2s", las, 34.12364)):
    S = spec(a, N); by = collections.defaultdict(list)
    for t in Vs: by[typ(t)].append(S[t])
    tot = S.sum()   # = 343 * N
    cls = collections.Counter(); Lam_R = 0.0
    for t in Vs:
        ty = typ(t)
        if t == (0,0,0): c = "0"
        elif 3 not in ty: c = "R (no 3)"; Lam_R += np.prod([lam[k] for k in ty]) * S[t]
        elif sum(1 for k in ty if k) == 1: c = "single 3"
        elif set(ty) >= {1,2,3}: c = "V^Gal (1,2,3)"
        else: c = "face, irrational"
        cls[c] += S[t]
    out[name] = (by, cls, tot, Lam_R, N)
    print(f"\n{name}: N={N}  min Ahat={S.min():.4f}  sum Ahat/343={tot/343:.4f}")
    for c in ("0", "R (no 3)", "single 3", "face, irrational", "V^Gal (1,2,3)"): print(f"   share {c:18s} {cls[c]/tot:.5f}")
    print(f"   Delsarte: Lam_R/(343 N)={Lam_R/(343*N):.5f}   1 - N/theta^3={1-N/th**3:.5f}")
print("\nfreq type   codes Ahat   Las2s Ahat   ratio")
for ty in sorted(out["codes"][0]):
    c = np.mean(out["codes"][0][ty]); l = np.mean(out["Las2s"][0][ty])
    print(f"{ty}  {c:10.3f}  {l:10.3f}  {(l/c if abs(c)>1e-9 else float('nan')):7.3f}")
