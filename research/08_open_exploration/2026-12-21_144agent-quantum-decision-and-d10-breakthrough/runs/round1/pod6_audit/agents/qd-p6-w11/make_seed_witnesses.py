#!/opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""Read campaign seeds (read-only) and write discrete_z7 witness wrappers
under this worker's directory so the pinned verifier can consume them.

The d5 and d8 seeds are whitespace-delimited text files with leading '#'
comment lines, not JSON witnesses; the d6 and d10 seeds are already
discrete_z7 JSON objects with fields in a different order and are copied
structurally (points preserved exactly).
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]  # .../runs/round1/pod6_audit/agents/qd-p6-w11 -> campaign
SEEDS = CAMPAIGN / "seeds"
OUT = HERE / "seed_witnesses"


def read_txt(path: Path):
    rows = []
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(tok) for tok in s.split()])
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {}

    # d5 M367 text seed
    pts = read_txt(SEEDS / "d5_M367.txt")
    assert len(pts) == 367 and all(len(p) == 5 for p in pts)
    obj = {
        "witness_id": "audit-qd-p6-w11-d5-M367-from-seed",
        "kind": "discrete_z7",
        "d": 5,
        "claimed_M": len(pts),
        "points": pts,
        "source": {
            "pod": "pod6",
            "agent": "qd-p6-w11",
            "method": "wrapped read-only seeds/d5_M367.txt for pinned verifier cross-check",
        },
        "notes": "Audit wrapper only; seed text converted losslessly to integer coordinates.",
    }
    (OUT / "d5_M367_witness.json").write_text(json.dumps(obj, separators=(",", ":")), encoding="utf-8")
    summary["d5_M367.txt"] = len(pts)

    # d6 M1120 JSON seed
    obj6 = json.loads((SEEDS / "d6_M1120.json").read_text(encoding="utf-8"))
    assert obj6["kind"] == "discrete_z7" and obj6["d"] == 6
    assert obj6["claimed_M"] == len(obj6["points"]) == 1120
    (OUT / "d6_M1120_witness.json").write_text(json.dumps(obj6, separators=(",", ":")), encoding="utf-8")
    summary["d6_M1120.json"] = len(obj6["points"])

    # d8 M12143 text seed
    pts = read_txt(SEEDS / "d8_M12143.txt")
    assert len(pts) == 12143 and all(len(p) == 8 for p in pts)
    obj = {
        "witness_id": "audit-qd-p6-w11-d8-M12143-from-seed",
        "kind": "discrete_z7",
        "d": 8,
        "claimed_M": len(pts),
        "points": pts,
        "source": {
            "pod": "pod6",
            "agent": "qd-p6-w11",
            "method": "wrapped read-only seeds/d8_M12143.txt for pinned verifier cross-check",
        },
        "notes": "Audit wrapper only; seed text converted losslessly to integer coordinates.",
    }
    (OUT / "d8_M12143_witness.json").write_text(json.dumps(obj, separators=(",", ":")), encoding="utf-8")
    summary["d8_M12143.txt"] = len(pts)

    # d10 M134705 JSON seed
    obj10 = json.loads((SEEDS / "d10_M134705.json").read_text(encoding="utf-8"))
    assert obj10["kind"] == "discrete_z7" and obj10["d"] == 10
    assert obj10["claimed_M"] == len(obj10["points"]) == 134705
    (OUT / "d10_M134705_witness.json").write_text(json.dumps(obj10, separators=(",", ":")), encoding="utf-8")
    summary["d10_M134705.json"] = len(obj10["points"])

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
