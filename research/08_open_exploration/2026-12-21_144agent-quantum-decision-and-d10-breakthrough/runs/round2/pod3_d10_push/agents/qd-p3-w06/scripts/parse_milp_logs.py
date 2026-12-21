"""Parse HiGHS logs from outputs/milp_*.log into JSON summaries (times, status,
primal/dual bound) because the python binding can hang during teardown after
HiGHS prints its Optimal report."""
import json, re, sys, glob
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent
rows = []
for f in sorted(glob.glob(str(HERE / "outputs" / "milp_*.log"))):
    t = Path(f).read_text(errors="replace")
    d = {"log": Path(f).name}
    m = re.search(r"tag (\S+) mask_bits (\d+) example_coset \(([^)]*)\) fiber_size (\d+) cosets (\d+) mode (\w+)", t)
    if m:
        d.update({"tag": m.group(1), "bits": int(m.group(2)), "fiber_size": int(m.group(4)),
                  "cosets": int(m.group(5)), "mode": m.group(6)})
    m = re.search(r"(\d+) rows, (\d+) cols", t)
    m2 = re.search(r"Status\s+(\w+)", t)
    if m2: d["status"] = m2.group(1)
    m3 = re.search(r"Primal bound\s+(-?[\d.eE+]+)", t)
    if m3: d["primal_bound"] = m3.group(1)
    m4 = re.search(r"Dual bound\s+(-?[\d.eE+]+)", t)
    if m4: d["dual_bound"] = m4.group(1)
    m5 = re.search(r"Gap\s+([\d.eE+%-]+)", t)
    if m5: d["gap"] = m5.group(1)
    m6 = re.search(r"Presolve: (\w+)", t)
    if m6: d["presolve"] = m6.group(1)
    rows.append(d)
    print(d)
(HERE / "outputs" / "milp_log_summary.json").write_text(json.dumps(rows, indent=1))
