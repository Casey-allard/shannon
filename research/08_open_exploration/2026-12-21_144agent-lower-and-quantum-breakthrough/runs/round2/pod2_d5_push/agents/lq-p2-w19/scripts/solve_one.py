#!/usr/bin/env python3
"""Reproduce a single band MILP solve: solve_one.py band c a w [time_limit] [cliques]."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from milp_solve import load_data, mask_from_spec, solve_mask  # noqa: E402

def main():
    kind, c, a, w = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    tl = float(sys.argv[5]) if len(sys.argv) > 5 else 20.0
    clq = len(sys.argv) > 6 and sys.argv[6] == "cliques"
    d = load_data(HERE.parent / "results" / "masks.pkl")  # regenerate via bitmask_scan.py first
    spec = (c, a, w)
    mask, sin_, Wm = mask_from_spec(d, kind, spec)
    out = solve_mask(mask, sin_, tl, use_cliques=clq)
    print(json.dumps({"kind": kind, "spec": spec, "S_in": sin_, "result": out}))

if __name__ == "__main__":
    main()
