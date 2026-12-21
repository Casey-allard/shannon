#!/usr/bin/env python3
"""Run a JSON plan of search configs with bounded subprocess concurrency."""
import json, os, subprocess, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
PY = "/opt/homebrew/opt/python@3.15/bin/python3"
def main():
    plan_path = Path(sys.argv[1])
    par = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    with open(plan_path) as f:
        plan = json.load(f)
    env = dict(os.environ)
    env.update({"CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
                "VECLIB_MAXIMUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"})
    running = []
    pending = list(plan)
    done = []
    t0 = time.time()
    while pending or running:
        while pending and len(running) < par:
            cfg = pending.pop(0)
            tag = cfg["tag"]
            rec = AGENT / "outputs/logs/records" / (tag + ".json")
            if rec.exists() and not cfg.get("force", False):
                done.append((tag, "cached"))
                continue
            cmd = [PY, "-B", "-W", "error", str(HERE / "run_search.py"),
                   "--tag", tag, "--K", str(cfg["K"]), "--obj", cfg["obj"],
                   "--init", cfg["init"], "--seed", str(cfg.get("seed", 0)),
                   "--steps", str(cfg.get("steps", 300)),
                   "--lr", str(cfg.get("lr", 0.02)),
                   "--lr-final-ratio", str(cfg.get("lr_final_ratio", 0.02))]
            logp = AGENT / "outputs/logs" / (tag + ".log")
            lf = open(logp, "w")
            p = subprocess.Popen(cmd, cwd=str(AGENT), env=env, stdout=lf,
                                 stderr=subprocess.STDOUT)
            running.append((p, tag, lf, time.time()))
        time.sleep(0.2)
        for item in list(running):
            p, tag, lf, ts = item
            rc = p.poll()
            if rc is not None:
                lf.close()
                running.remove(item)
                done.append((tag, rc))
                print("finished", tag, "rc", rc, "t=%.1f" % (time.time() - ts), flush=True)
    print("ALL DONE n=", len(done), "wall=%.1f" % (time.time() - t0))
    bad = [x for x in done if x[1] not in ("cached", 0)]
    if bad:
        print("FAILURES", bad)
        sys.exit(1)
if __name__ == "__main__":
    main()
