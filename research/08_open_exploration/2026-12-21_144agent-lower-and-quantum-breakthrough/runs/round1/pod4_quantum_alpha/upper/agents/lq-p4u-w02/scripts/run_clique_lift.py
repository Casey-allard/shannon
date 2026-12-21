#!/usr/bin/env python3
"""w02: run the tractable degree-4 clique-localizer lift with CLARABEL.

The reduced-block builder is the shared exact formulation of seat 6
(lq-p4u-w06, `clique_localizers.py`, read-only import).  It contains:
  * the exact degree<=3 baseline SDP blocks (M2 50x50/49x49; ten site
    localizer blocks 21,10,6,3,12,6,12,6,24,12 at m=11),
  * the ten doubled clique-localizer blocks K_i(Q0) = [[L_H2, L_HA],
    [L_AH, L_A2]] >= 0 of sizes 42,20,12,6,24,12,24,12,48,24 at m=11,
  * the baseline sum identities, scalar normalization bounds and zero products.
New degree-4 moments: X (20 real, Aut-invariant), E (1463 real), T (3082 real):
total parameters 392+20+1463+3082 = 4957.

Writes only inside this agent directory:
  outputs/clique_lift_m{m}.json
  outputs/clique_lift_m{m}_arrays.npz
"""
from __future__ import annotations
import importlib.util, json, sys, time
from pathlib import Path
import numpy as np

OWN = Path(__file__).resolve().parent.parent
UP = OWN.parent
W06 = UP / "lq-p4u-w06" / "clique_localizers.py"


def load_w06():
    spec = importlib.util.spec_from_file_location("w06_clique_localizers", str(W06))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ms = [int(x) for x in sys.argv[1:]] or [10, 11]
    mod = load_w06()
    for m in ms:
        t0 = time.time()
        arrs = {}
        rec, layout, blocks, funcs, orb = mod.solve_m(
            m, mode="maxp", p_fixed=None, out_arrays=arrs
        )
        out = OWN / "outputs" / f"clique_lift_m{m}.json"
        with open(out, "w", encoding="utf-8") as fh:
            json.dump(rec, fh, indent=2, default=str)
        npz = OWN / "outputs" / f"clique_lift_m{m}_arrays.npz"
        np.savez_compressed(str(npz), **arrs)
        print(
            f"[w02] m={m} done status={rec['solve']['status']} "
            f"obj={rec['solve'].get('objective_value')} "
            f"elapsed={time.time()-t0:.1f}s wrote {out.name}, {npz.name}",
            flush=True,
        )


if __name__ == "__main__":
    main()
