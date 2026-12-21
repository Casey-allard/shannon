"""Exact alpha for slice cavities of d=6 M=1120 (only those with greedy UB > removed)."""
import json, os, sys, time
import probe_d6 as lib
HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.abspath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))
D = 6


def main():
    pts = lib.load_points(START)
    with open(os.path.join(HERE, "cavities.json")) as f:
        cav = json.load(f)
    slices = cav["slices"]
    todo = [i for i, s in enumerate(slices) if s["greedy_ub"] > s["removed"]]
    print("total slices", len(slices), "todo (UB>removed)", len(todo), flush=True)
    results = []
    t0 = time.time()
    for cnt, i in enumerate(todo):
        s = slices[i]
        coords = [lib.vid_to_pt(x, D) for x in s["cav_ids"]]
        t1 = time.time()
        a, chosen, timed = lib.make_mis_solver(coords, time_limit=5.0)
        dt = time.time() - t1
        rec = {"idx": i, "c1": s["c1"], "c2": s["c2"], "a1": s["a1"], "a2": s["a2"],
               "removed": s["removed"], "cavity": s["cavity"], "greedy_ub": s["greedy_ub"],
               "greedy_lb": s["greedy_lb"], "alpha": a, "gain": a - s["removed"],
               "timed": timed, "time": dt}
        if a > s["removed"]:
            rec["chosen"] = [list(x) for x in chosen]
            rec["new_M"] = len(pts) - s["removed"] + a
            print("IMPROVING SLICE!", rec.get("new_M"), rec["c1"], rec["c2"], rec["a1"], rec["a2"], "gain", rec["gain"], flush=True)
        results.append(rec)
        if cnt % 25 == 0 or a > s["removed"]:
            print(f"[{cnt}/{len(todo)}] slice {rec['c1']}{rec['c2']} ({rec['a1']},{rec['a2']}) rem {rec['removed']} cav {rec['cavity']} alpha {a} gain {rec['gain']} timed {timed} {dt:.2f}s", flush=True)
    print("done in", time.time() - t0, "timed count", sum(r["timed"] for r in results),
          "gain hist", sorted(__import__("collections").Counter(r["gain"] for r in results).items()), flush=True)
    with open(os.path.join(HERE, "exact_slices.json"), "w") as f:
        json.dump({"results": results, "timed_count": sum(r["timed"] for r in results)}, f)
    print("saved exact_slices.json", flush=True)


if __name__ == "__main__":
    main()
