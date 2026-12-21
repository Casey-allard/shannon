"""Plateau (1-for-1 swap) random-walk probe from M=1120 with 1-for-2 checks."""
import json
import time
from pathlib import Path

import numpy as np

from z7core import Core, unflatten, verify_direct

HERE = Path(__file__).resolve().parent
START = HERE.parents[1] / "START_d6_M1120.json"
D = 6


def load_points(path):
    obj = json.loads(Path(path).read_text())
    return [tuple(int(x) for x in p) for p in obj["points"]]


def scan_one_for_two(core):
    """Return list of (p_flat, q1_flat, q2_flat) improving 1-for-2 moves."""
    out = []
    for v in list(core.S):
        p = unflatten(v, D)
        idx = core.nbr_indices(p)
        core.cnt[idx] -= 1
        cand = idx[core.cnt[idx] == 0]
        core.cnt[idx] += 1
        if len(cand) < 2:
            continue
        cps = [unflatten(int(u), D) for u in cand]
        for i in range(len(cps)):
            for j in range(i + 1, len(cps)):
                if any(2 <= ((a - b) % 7) <= 5 for a, b in zip(cps[i], cps[j])):
                    out.append((int(v), int(cand[i]), int(cand[j])))
                    break
            else:
                continue
            break
    return out


def main():
    rng = np.random.default_rng(2026122122)
    pts = load_points(START)
    core = Core(D)
    core.populate(pts)
    hist = np.bincount(core.cnt.astype(np.int64))
    print("cnt histogram (0..max):", hist.tolist(), flush=True)
    swappable_counts = []
    for v in core.S:
        p = unflatten(v, D)
        idx = core.nbr_indices(p)
        core.cnt[idx] -= 1
        cand = idx[core.cnt[idx] == 0]
        core.cnt[idx] += 1
        swappable_counts.append(max(0, len(cand) - 1))
    print("swappable alternatives per selected point hist:",
          np.bincount(swappable_counts).tolist(), flush=True)

    S = core.S  # list of flat ints
    t0 = time.time()
    swaps = 0
    steps = 0
    check_every = 250
    print("starting plateau walk", flush=True)
    for step in range(1, 300001):
        i = int(rng.integers(len(S)))
        pv = int(S[i])
        idx = core.nbr_indices(unflatten(pv, D))
        core.cnt[idx] -= 1
        cand = idx[core.cnt[idx] == 0]
        # candidate alternatives exclude the removed point itself
        alt = cand[cand != pv]
        if len(alt) > 0:
            q = int(alt[int(rng.integers(len(alt)))])
            qidx = core.nbr_indices(unflatten(q, D))
            core.cnt[qidx] += 1
            core.Sset.remove(pv)
            core.Sset.add(q)
            S[i] = q
            swaps += 1
        else:
            core.cnt[idx] += 1
        steps = step
        if step % check_every == 0:
            imp = scan_one_for_two(core)
            if imp:
                print(f"FOUND 1-for-2 at step {step} swaps {swaps}: {imp[0]}", flush=True)
                p, q1, q2 = imp[0]
                core.remove(p)
                core.add(unflatten(q1, D))
                core.add(unflatten(q2, D))
                print("new M", len(core.S), "verify", verify_direct(core.points(), D), flush=True)
                out = {
                    "witness_id": "lq-p1-w07-d6-M%d-plateau-v1" % len(core.S),
                    "kind": "discrete_z7", "d": D, "claimed_M": len(core.S),
                    "points": [list(p) for p in core.points()],
                    "source": {"pod": "pod1_d6_push", "agent": "lq-p1-w07",
                               "method": "plateau 1-for-1 swaps + 1-for-2 from M1120 seed"},
                    "notes": "step %d swaps %d" % (step, swaps),
                }
                (HERE / ("candidate_M%d.json" % len(core.S))).write_text(json.dumps(out, indent=2) + "\n")
                break
            if step % (check_every * 20) == 0:
                print(f"step {step} swaps {swaps} no improvement, elapsed {time.time()-t0:.2f}s", flush=True)
    print(f"done steps={steps} swaps={swaps} M={len(core.S)} elapsed={time.time()-t0:.2f}s", flush=True)
    print("final verify direct", verify_direct(core.points(), D), flush=True)


if __name__ == "__main__":
    main()
