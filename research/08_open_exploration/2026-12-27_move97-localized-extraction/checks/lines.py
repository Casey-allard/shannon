"""Exact minimum mean occupied mass on full lines over all coordinate orders."""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

ROOT = next(p for p in Path(__file__).resolve().parents if (p/"lakefile.toml").exists())


sys.path.insert(0, str(ROOT/'scripts'))
from calibration_suite import c5_nonlinear_keyed_flat_4d


def minimum(words, q=7):
    n = len(words[0])
    N = q**n
    total = (1<<N)-1
    strides = [q**i for i in range(n)]
    low = {s: (total//((1<<(q*s))-1))*((1<<s)-1) for s in strides}

    def shift(x, s):
        return ((x<<s) & (total ^ low[s])) | ((x>>((q-1)*s)) & low[s])

    centers = 0
    for w in words:
        assert len(w)==n and all(0<=a<q for a in w)
        centers |= 1<<sum(a*s for a,s in zip(w,strides))
    start = centers
    for s in strides:
        start |= shift(start,s)
    assert start.bit_count()==len(words)*2**n
    # Keep sets for a single layer. All parents give the same expanded set.
    layer = {0: start}
    dp = {0:(Q(0),())}
    for _ in range(n):
        following = {}
        for mask, cells in layer.items():
            for i,s in enumerate(strides):
                if mask & (1<<i):
                    continue
                target = mask | (1<<i)
                expanded = cells | shift(cells,s)
                assert following.setdefault(target,expanded)==expanded
                full = cells
                for r in range(1,q):
                    full &= cells>>(r*s)
                mass = Q(q*(full & low[s]).bit_count(),cells.bit_count())
                candidate = (dp[mask][0]+mass, dp[mask][1]+(i,))
                dp[target] = min(dp.get(target,candidate),candidate)
        layer = following
    score, order = dp[(1<<n)-1]
    return score/n,order


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for code in ([(i,2*i%5) for i in range(5)],c5_nonlinear_keyed_flat_4d()):
        val,order = minimum(code,5)
        assert val >= Q(1,2)
        print('C5',len(code),val,order)
    for d,m in [(2,10),(3,33),(4,108),(5,367),(7,3686)]:
        source = ROOT / f"external/c7_proof_bundle/certificates/witness_k{d}_{m}.json"
        words = json.loads(source.read_text())["words"]
        assert len(words)==m
        value,order = minimum(words)
        print(d, m, value, float(value), order)
    path = ROOT / ("research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
                   "runs/round1/pod4_witness/data/d8_stage21_12143.txt")
    words = [list(map(int,s.split())) for s in path.read_text().splitlines()
             if s.strip() and not s.startswith("#")]
    assert len(words)==12143
    value,order = minimum(words)
    print(8, len(words), value, float(value), order)
