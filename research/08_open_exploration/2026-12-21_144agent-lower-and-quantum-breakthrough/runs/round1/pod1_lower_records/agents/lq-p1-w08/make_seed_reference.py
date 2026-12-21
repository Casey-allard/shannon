"""Write a reference-only copy of the read-only seed in WITNESS_FORMAT layout.

This is NOT a claimed new record; it is a reference input so verify_witness.py
can produce a two-method exact receipt + SHA-256 for the best verified M=1118.
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEED = CAMP / "seeds" / "d6_M1118.txt"


def main():
    pts = []
    with open(SEED, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append([int(x) for x in s.split()])
    pts = sorted(pts)
    obj = {
        "witness_id": "pod1-d6-M1118-reference-seed-only",
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": "pod1_lower_records", "agent": "lq-p1-w08",
                   "method": "read-only campaign seed re-copy for exact reference verification"},
        "notes": ("REFERENCE ONLY: this is the read-only input seed seeds/d6_M1118.txt, "
                  "not a new record. M=1118 does NOT beat the certified baseline (needs 1198)."),
    }
    out = HERE / "logs" / "seed_reference_d6_M1118.json"
    out.write_text(json.dumps(obj, separators=(",", ":")))
    print(out)


if __name__ == "__main__":
    main()
