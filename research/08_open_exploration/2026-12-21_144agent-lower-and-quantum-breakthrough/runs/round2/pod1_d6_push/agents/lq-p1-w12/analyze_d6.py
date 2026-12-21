"""Analyse d=6 M=1120 start witness: exact verification, cover profile, structure."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np

import d6lib
import lns6

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
START = ROOT / "START_d6_M1120.json"

doc, pts_list = d6lib.load_witness_json(START)
pts = np.array(pts_list, dtype=np.int64)
M = len(pts)
print("start:", doc.get("witness_id"), "claimed", doc.get("claimed_M"), "len", M)
print("sha256:", d6lib.sha256_file(START))
ok, detail = d6lib.verify_two_methods(pts)
print("verify_two_methods:", ok, json.dumps(detail, sort_keys=True))

flat = lns6.flat_of(pts)
st = lns6.State(flat)
prof = st.profile()
print("cover sum:", int(st.cover.sum()), "expected", M * 729)
print("cover distribution:", prof)
free = prof.get(0, 0)
print("free vertices:", free, "=> maximal:", free == 0)

print("\n1D marginals:")
for ax in range(6):
    print(" axis %d:" % ax, [int((pts[:, ax] == k).sum()) for k in range(7)])

print("\npair chi2 / joint tables:")
pair_stats = []
for a, b in combinations(range(6), 2):
    tab = np.zeros((7, 7), dtype=np.int32)
    np.add.at(tab, (pts[:, a], pts[:, b]), 1)
    exp = M / 49.0
    chi2 = float(((tab - exp) ** 2 / exp).sum())
    pair_stats.append({"a": a, "b": b, "chi2": chi2, "table": tab.tolist()})
pair_stats.sort(key=lambda r: -r["chi2"])
for r in pair_stats[:6]:
    print(" pair (%d,%d) chi2=%.1f" % (r["a"], r["b"], r["chi2"]))
    print(np.array(r["table"]))

print("\npairwise cyclic Chebyshev distance counts (ordered, i!=j):")
hist = np.zeros(4, dtype=np.int64)
deg2 = np.zeros(M, dtype=np.int32)
for s in range(0, M, 256):
    e = min(M, s + 256)
    diff = np.abs(pts[s:e, None, :] - pts[None, :, :])
    dist = np.minimum(diff, 7 - diff).max(axis=2)
    for dd in (1, 2, 3):
        hist[dd] += int((dist == dd).sum())
    deg2[s:e] = (dist == 2).sum(axis=1)
for dd in (1, 2, 3):
    print("  dist=%d : %d ordered ; per-point avg %.3f" % (dd, hist[dd], hist[dd] / M))
print("deg2 (distance-2 degree): min %d max %d mean %.3f" % (deg2.min(), deg2.max(), deg2.mean()))

# private vertices per point (cover==1)
priv = int(prof.get(1, 0))
priv_cnt = np.zeros(M, dtype=np.int32)
for i, f in enumerate(flat):
    nb = lns6.box_flat(lns6.DIGITS[int(f)])
    priv_cnt[i] = int((st.cover[nb] == 1).sum())
assert int(priv_cnt.sum()) == priv, (priv_cnt.sum(), priv)
vals, cc = np.unique(priv_cnt, return_counts=True)
print("\ncover==1 vertices:", priv, "; private count per point: min %d max %d mean %.2f" % (
    priv_cnt.min(), priv_cnt.max(), priv_cnt.mean()), "hist:", {int(a): int(b) for a, b in zip(vals, cc)})

summary = {
    "start": str(START), "witness_id": doc.get("witness_id"), "sha256": d6lib.sha256_file(START),
    "M": M, "verify_ok": bool(ok), "verify_detail": detail,
    "cover_sum": int(st.cover.sum()), "cover_distribution": prof, "free_vertices": free,
    "marginals": [[int((pts[:, ax] == k).sum()) for k in range(7)] for ax in range(6)],
    "pair_chi2": [{k: r[k] for k in ("a", "b", "chi2")} for r in pair_stats],
    "distance_hist": {str(dd): int(hist[dd]) for dd in (1, 2, 3)},
    "deg2": {"min": int(deg2.min()), "max": int(deg2.max()), "mean": float(deg2.mean())},
    "private_vertices": priv, "private_owner_hist": {int(a): int(b) for a, b in zip(vals, cc)},
}
(HERE / "analyze_d6_output.json").write_text(json.dumps(summary, indent=1) + "\n")
