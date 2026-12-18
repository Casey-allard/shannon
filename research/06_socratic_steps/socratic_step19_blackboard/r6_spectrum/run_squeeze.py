"""Driver: decide relations with CP-SAT; save witnesses; results to logs/squeeze_results.jsonl."""
import json, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from relgraphs import solve_cpsat, screen

HERE = os.path.dirname(os.path.abspath(__file__))

def T(mult, *factors):
    return {"mult": mult, "factors": list(factors)}

CASES = {
    # sanity
    "san_C7bar_le_C5": {"left": [T(1, "C7bar")], "right": [T(1, "C5")]},
    "san_C5_le_C7bar": {"left": [T(1, "C5")], "right": [T(1, "C7bar")]},   # false: theta 2.236 > 2.11
    "san_C5_le_C7": {"left": [T(1, "C5")], "right": [T(1, "C7")]},
    "san_C7_le_C5": {"left": [T(1, "C7")], "right": [T(1, "C5")]},       # false
    "san_K5_le_C5sq": {"left": [T(5)], "right": [T(1, "C5", "C5")]},
    "san_K7_le_C7xC7bar": {"left": [T(7)], "right": [T(1, "C7", "C7bar")]},
    # n = 2 analogues
    "n2_C7bar2_le_2C5": {"left": [T(1, "C7bar", "C7bar")], "right": [T(2, "C5")]},   # chi_f kills
    "n2_C7bar2_le_2C5_K1": {"left": [T(1, "C7bar", "C7bar")], "right": [T(2, "C5"), T(1)]},
    "n2_C7bar2_le_C5_K2": {"left": [T(1, "C7bar", "C7bar")], "right": [T(1, "C5"), T(2)]},
    # the Stage-34 squeeze A1
    "A1_C7bar3_le_2C5sq_K1": {"left": [T(1, "C7bar", "C7bar", "C7bar")], "right": [T(2, "C5", "C5"), T(1)]},
}

if __name__ == "__main__":
    names = sys.argv[1:] or list(CASES)
    out = open(os.path.join(HERE, "logs", "squeeze_results.jsonl"), "a")  # closed at end
    for name in names:
        spec = CASES[name]
        scr = screen(spec)
        res = solve_cpsat(spec, workers=14)
        rec = {"name": name, "spec": spec, "screen": scr, "status": res["status"],
               "seconds": round(res["seconds"], 2), "nonadj_pairs": res["nonadj_pairs"]}
        if "witness" in res:
            wpath = os.path.join(HERE, "witnesses", name + ".json")
            with open(wpath, "w") as fh:
                json.dump({"spec": spec, "witness": res["witness"]}, fh)
            rec["witness_file"] = os.path.relpath(wpath, HERE)
        print(json.dumps(rec), flush=True)
        out.write(json.dumps(rec) + "\n"); out.flush()
    out.close()
