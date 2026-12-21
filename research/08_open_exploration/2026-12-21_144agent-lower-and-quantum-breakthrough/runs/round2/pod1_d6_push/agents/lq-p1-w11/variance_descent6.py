"""Iterative best-variance-gain one-point relocation descent from d=6 M=1120,
with insertable-cell filling and 1-for-2 exchange checks at every step.
Saves every verified M improvement as WITNESS_FORMAT JSON + sha256."""
import hashlib
import json
import os
import time

import numpy as np

import common6
import ops6
from state6 import State

BASE = os.path.dirname(os.path.abspath(__file__))
WIT = os.path.normpath(os.path.join(BASE, "../../START_d6_M1120.json"))


def main():
    t0 = time.perf_counter()
    pts, obj = common6.read_witness(WIT)
    state = State(pts)
    theta6 = common6.THETA7 ** 6
    mean0 = state.M / theta6
    print(f"start M={state.M} F={state.F:.9f} var={state.F/common6.NGRID - mean0**2:.12f}")

    tracker = {"start_witness": WIT, "start_M": len(pts),
               "start_file_sha256": hashlib.sha256(open(WIT, "rb").read()).hexdigest()
               if False else None, "witnesses": [], "best_M": len(pts)}
    with open(WIT, "rb") as fh:
        tracker["start_file_sha256"] = hashlib.sha256(fh.read()).hexdigest()

    trace = []
    events = []
    max_steps = 400
    for step in range(max_steps):
        # 1) insert any newly insertable cells
        zeros = np.flatnonzero(state.m == 0)
        if len(zeros):
            beforeM = state.M
            added = ops6.add_insertables(state)
            events.append({"step": step, "type": "insert", "zeros": int(len(zeros)),
                           "added": [common6.decode_flat(np.array([z]))[0].tolist() for z in added],
                           "M_before": beforeM, "M_after": state.M})
            print(f"step {step}: INSERTED {len(added)} cells -> M={state.M}")
            ops6.verify_and_save(state, BASE, "variance-insert",
                                 tracker, notes=f"insert at step {step}")
            continue
        scan = ops6.scan_relocations(state)
        if scan["L"] == 0:
            print(f"step {step}: no relocation candidates; stop")
            break
        exch = ops6.find_exchanges(scan["groups"], state)
        if exch:
            e = exch[0]
            a_idx = e["a_idx"]
            state.remove_point(a_idx)
            # after removal, x and y should be insertable and mutually independent
            state.add_point(np.array(e["x"], dtype=np.int64))
            state.add_point(np.array(e["y"], dtype=np.int64))
            events.append({"step": step, "type": "exchange", "exchange": e,
                           "M_after": state.M})
            print(f"step {step}: EXCHANGE {e['a']} -> {e['x']}, {e['y']} -> M={state.M}")
            ops6.verify_and_save(state, BASE, "variance-exchange",
                                 tracker, notes=f"1-for-2 exchange at step {step}")
            continue
        delta = scan["delta"]
        bi = int(np.argmin(delta))
        best = float(delta[bi])
        if not (best < -1e-9):
            print(f"step {step}: no negative variance gain (best={best:.9f}); stop")
            break
        ai = int(scan["owner"][bi])
        x = scan["x"][bi].copy()
        a = state.pts[ai].copy()
        state.relocate(ai, x)
        rec = {"step": step, "type": "relocate", "ai": ai, "a": a.tolist(),
               "x": x.tolist(), "delta_sum_sq": best,
               "F": state.F, "M": state.M}
        trace.append(rec)
        if step < 30 or step % 10 == 0:
            var = state.F / common6.NGRID - (state.M / theta6) ** 2
            print(f"step {step}: {a.tolist()} -> {x.tolist()} dF={best:.9f} F={state.F:.6f} var={var:.12f} M={state.M}")
        # periodic consistency check of incremental fields
        if step % 25 == 0 and step > 0:
            G2 = common6.G_field_from_phi(state.phi)
            err = float(np.max(np.abs(G2 - state.G)))
            merr = int(np.max(np.abs(state.m)))
            if err > 1e-7:
                print(f"  step {step}: G drift {err:.3e}; resyncing")
                state.resync()

    # final resync and exact field check
    F_before = state.F
    state.resync()
    print(f"after resync: F before={F_before:.9f} after={state.F:.9f} diff={state.F-F_before:.3e}")
    var = state.F / common6.NGRID - (state.M / theta6) ** 2
    final_M = state.M
    final_pts = state.pts[:state.M].copy()
    vd = common6.verify_direct(final_pts)
    vb = common6.verify_bitmask(final_pts)
    print(f"FINAL M={final_M} F={state.F:.9f} var={var:.12f} verify_direct={vd['ok']} verify_bitmask={vb['ok']}")

    out = {
        "start_M": len(pts), "final_M": final_M, "final_F": state.F,
        "final_var": var, "steps_relocated": len(trace),
        "events": events, "trace": trace,
        "final_verify_direct": vd, "final_verify_bitmask": vb,
        "best_M": tracker.get("best_M"), "witnesses": tracker.get("witnesses", []),
        "seconds": time.perf_counter() - t0,
    }
    with open(os.path.join(BASE, "variance_descent_output.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    # save final points of descent as checkpoint (non-record)
    cp = os.path.join(BASE, f"descent_points_M{final_M}.json")
    with open(cp, "w", encoding="utf-8") as f:
        json.dump({"M": final_M, "points": final_pts.tolist(),
                   "verify_direct": vd["ok"], "verify_bitmask": vb["ok"],
                   "tag": "variance-descent-checkpoint"}, f, separators=(",", ":"))
    print(f"saved checkpoint {cp}; seconds={time.perf_counter()-t0:.2f}")


if __name__ == "__main__":
    main()
