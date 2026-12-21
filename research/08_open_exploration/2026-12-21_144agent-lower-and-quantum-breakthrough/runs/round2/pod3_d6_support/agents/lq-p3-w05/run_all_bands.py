#!/usr/bin/env python3
"""Run all 42 two-layer band MILP releases (6 coords x 7 adjacent value bands).

Priority: all coord-0 bands get a 120 s HiGHS limit; other coordinates 45 s.
Explicit per-band time limits are recorded in each output JSON.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_all_bands.py
"""
from __future__ import annotations

import concurrent.futures
import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PY = "/opt/homebrew/opt/python@3.15/bin/python3"
OUT = HERE / "output"
OUT.mkdir(exist_ok=True)

T_LIMIT = {0: 120.0}
DEFAULT_T = 45.0


def run_one(coord: int, c: int):
    tlim = T_LIMIT.get(coord, DEFAULT_T)
    tag = f"c{coord}_v{c}_{(c + 1) % 7}"
    outp = OUT / f"band_{tag}.json"
    t0 = time.time()
    env = dict(__import__("os").environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    p = subprocess.run([PY, "-B", "-W", "error", str(HERE / "band_release.py"),
                        str(coord), str(c), str(tlim)],
                       capture_output=True, text=True, env=env,
                       timeout=tlim + 180)
    wall = time.time() - t0
    rec = None
    if outp.exists():
        with open(outp) as f:
            rec = json.load(f)
    return {"coord": coord, "c": c, "tag": tag, "tlim": tlim,
            "returncode": p.returncode, "wall_s": round(wall, 2),
            "stderr_tail": p.stderr[-500:] if p.returncode else "",
            "record": rec}


def main():
    tasks = [(j, c) for j in range(6) for c in range(7)]
    results = []
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=7) as ex:
        futs = [ex.submit(run_one, j, c) for j, c in tasks]
        for fut in concurrent.futures.as_completed(futs):
            r = fut.result()
            results.append(r)
            rec = r.get("record")
            if rec:
                print(f"{r['tag']}: cand={rec['candidates']} edges={rec['edges']} "
                      f"cur={rec['cur_band_size']} inc={rec['incumbent']} "
                      f"status={rec['milp']['status']} nodes={rec['milp']['mip_node_count']} "
                      f"solve={rec['milp']['solve_time_s']}s improved={rec['improved_over_1120']}",
                      flush=True)
            else:
                print(f"{r['tag']}: FAILED rc={r['returncode']} {r['stderr_tail'][:200]}", flush=True)
    results.sort(key=lambda r: (r["coord"], r["c"]))
    with open(OUT / "all_bands_results.json", "w") as f:
        json.dump({"elapsed_s": round(time.time() - t0, 2),
                   "n_problems": len(results),
                   "results": results}, f, indent=1, sort_keys=True)
        f.write("\n")
    print(f"wrote all_bands_results.json elapsed={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
