"""Shared exact helpers for qd-p3-w21 (d=11, d=12 non-K5 lifts)."""
from __future__ import annotations
import json, hashlib, itertools, os
from pathlib import Path

CAMP = Path(__file__).resolve().parents[6] if False else None  # filled at runtime
ROOT = Path(__file__).resolve().parents[6]  # campaign root
AGENT = Path(__file__).resolve().parents[1]
PRIOR = ROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"

B_NUM = 32588407547461085
B_DEN = 10**16

def beats_baseline(M: int, d: int) -> bool:
    return M * (10 ** (16 * d)) > B_NUM ** d

def root_float(M: int, d: int) -> float:
    return float(M) ** (1.0 / d)

def parse_txt(path: Path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts

def parse_json_witness(path: Path):
    obj = json.loads(Path(path).read_text())
    return [tuple(p) for p in obj["points"]], obj

def load_d7():
    # prior-campaign verified seed d7 M=3686 (copied into scripts/ with provenance)
    return parse_txt(Path(__file__).resolve().parent / "seed_d7_M3686.txt")

def load_seeds():
    """All available seeds (verified independently elsewhere in this agent)."""
    return {
        1: [(0,), (2,), (4,)],
        2: parse_json_witness(AGENT / "witnesses" / "qd-p3-w21-d2-M10-v1.json")[0],
        3: [tuple(p) for p in json.loads((Path(__file__).resolve().parent / "seed_d3_M33.json").read_text())["points"]],
        4: parse_txt(PRIOR / "seeds" / "d4_M108.txt"),
        5: parse_txt(ROOT / "seeds" / "d5_M367.txt"),
        6: parse_json_witness(ROOT / "seeds" / "d6_M1120.json")[0],
        7: load_d7(),
        8: parse_txt(ROOT / "seeds" / "d8_M12143.txt"),
        10: parse_json_witness(ROOT / "seeds" / "d10_M134705.json")[0],
    }

def cyclic_conflict(a, b):
    return all(min(abs(x - y), 7 - abs(x - y)) <= 1 for x, y in zip(a, b))

def product(A, B, da):
    return [tuple(a) + tuple(b) for a in A for b in B]

def encode_points(pts, d):
    """Little-endian base-7 integer key per point."""
    arr = []
    for p in pts:
        v = 0
        for i in range(d - 1, -1, -1):
            v = v * 7 + int(p[i])
        arr.append(v)
    return arr

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def write_witness(path: Path, wid, d, pts, kind="discrete_z7", extra=None):
    obj = {"witness_id": wid, "kind": kind, "d": d, "claimed_M": len(pts),
           "points": [list(map(int, p)) for p in pts]}
    if extra:
        obj.update(extra)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, separators=(",", ":")))
    return obj
