#!/usr/bin/env python3
"""Part (c): collect distinct d=5 M=367 independent sets from READ-ONLY prior
campaign artifacts, re-verify them exactly, and compute their exact private
pair census (t = number of q not in I with N(q) cap I = {r}).

Sources:
  - seeds/d5_M367.txt (campaign seed)
  - all prior-campaign JSON files matching '"claimed_M": 367' (77 files)
  - prior canonical PS I5 from lq-p3-w09/base_data.json

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scan_prior_codes.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
import subprocess
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
PRIOR_ROOT = CAMPAIGN_ROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
SEED_PATH = CAMPAIGN_ROOT / "seeds" / "d5_M367.txt"
D = 5
OFFS5 = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=D)]


def load_seed():
    pts = []
    for line in SEED_PATH.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in s.split()))
    return pts


def is_independent_exact(ps):
    S = set(ps)
    # For each offset b in Z7^5, count ordered pairs x, x+b both in S.
    cnt = 0
    for b in OFFS5:
        if b == (0, 0, 0, 0, 0):
            continue
        for p in ps:
            q = tuple((p[k] + b[k]) % 7 for k in range(D))
            if q in S:
                cnt += 1
    return cnt == 0, cnt


def private_pairs(I):
    S = set(I)
    cnt = {}
    for r in I:
        for e in OFFS5:
            q = tuple((r[k] + e[k]) % 7 for k in range(D))
            cnt[q] = cnt.get(q, 0) + 1
    pairs = []
    for q, c in cnt.items():
        if q in S:
            assert c == 1
            continue
        if c == 1:
            rs = [r for r in I if all(min((r[k] - q[k]) % 7, (q[k] - r[k]) % 7) <= 1 for k in range(D))]
            assert len(rs) == 1
            pairs.append((rs[0], q))
    pairs.sort(key=lambda rq: rq[1])
    hist = {}
    for q, c in cnt.items():
        hist[c] = hist.get(c, 0) + 1
    return pairs, hist


def code_hash(I):
    s = ";".join(",".join(str(x) for x in p) for p in sorted(I))
    return hashlib.sha256(s.encode()).hexdigest()


def extract_point_lists(obj, out):
    """Recursively collect lists that look like a list of 5D integer points."""
    if isinstance(obj, list):
        if len(obj) == 367 and all(isinstance(p, list) and len(p) == 5 and
                                   all(isinstance(x, int) and not isinstance(x, bool) and 0 <= x < 7 for x in p)
                                   for p in obj):
            out.append([tuple(p) for p in obj])
            return
        # only shallow recurse to avoid scanning giant arrays deeply
        for x in obj[:50]:
            if isinstance(x, (dict, list)):
                extract_point_lists(x, out)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(v, (dict, list)):
                extract_point_lists(v, out)


def main():
    # grep -l '"claimed_M": *367' runs --include='*.json' inside the prior campaign
    proc = subprocess.run(
        ["grep", "-rl", '"claimed_M": *367', "runs", "--include=*.json"],
        cwd=str(PRIOR_ROOT), capture_output=True, text=True, check=True)
    files = [PRIOR_ROOT / line for line in proc.stdout.splitlines() if line.strip()]
    # add canonical PS base_data and all witness/library files explicitly
    extra = [
        PRIOR_ROOT / "runs/round1/pod3_blowup/agents/lq-p3-w09/base_data.json",
        PRIOR_ROOT / "runs/round2/pod2_d5_push/agents/lq-p2-w22/library_summary.json",
    ]
    files += [p for p in extra if p.exists()]
    # also directly glob the library dir (all lib_*.json)
    libdir = PRIOR_ROOT / "runs/round2/pod2_d5_push/agents/lq-p2-w22/library"
    if libdir.exists():
        files += sorted(libdir.glob("lib_*.json"))
    # also scan all 367-named json under runs to catch missing claimed_M formatting
    files += sorted(set(PRIOR_ROOT.glob("runs/**/*367*.json")))
    files = sorted(set(files))

    codes = {}  # hash -> record

    def add_code(pts, source, note=""):
        if len(pts) != 367 or len(set(pts)) != 367:
            return
        if not all(len(p) == 5 and all(0 <= x < 7 for x in p) for p in pts):
            return
        h = code_hash(pts)
        if h in codes:
            codes[h]["sources"].append(source)
            return
        ok, conflicts = is_independent_exact(pts)
        if not ok:
            return
        pairs, hist = private_pairs(pts)
        codes[h] = {
            "hash": h,
            "sources": [source],
            "note": note,
            "t_private_pairs": len(pairs),
            "private_pairs": [[list(r), list(q)] for r, q in pairs],
            "coverage_histogram": {str(k): hist[k] for k in sorted(hist)},
            "points": [list(p) for p in pts],
            "conflicts": conflicts,
        }

    # campaign seed
    add_code(load_seed()[:], "seeds/d5_M367.txt", "campaign seed")
    # canonical PS
    bd = json.loads((PRIOR_ROOT / "runs/round1/pod3_blowup/agents/lq-p3-w09/base_data.json").read_text())
    add_code([tuple(p) for p in bd["canonical_PS_I5"]], "prior_w09/base_data.json:canonical_PS_I5", "canonical PS")

    # scan files
    nfiles_ok = 0
    for f in files:
        if not f.exists() or f.stat().st_size > 30_000_000:
            continue
        try:
            obj = json.loads(f.read_text())
        except Exception:
            continue
        nfiles_ok += 1
        pts_lists = []
        extract_point_lists(obj, pts_lists)
        for i, pts in enumerate(pts_lists):
            rel = str(f.relative_to(PRIOR_ROOT))
            add_code(pts, rel + (f"#points[{i}]" if i else ""))

    out = {
        "prior_json_files_listed": len(files),
        "prior_json_files_parsed": nfiles_ok,
        "distinct_valid_367_codes": len(codes),
        "codes": sorted(codes.values(), key=lambda c: (-c["t_private_pairs"], c["hash"])),
    }
    (AGENT_DIR / "prior_codes_census.json").write_text(json.dumps(out, indent=1) + "\n")
    print("distinct valid 367 codes:", len(codes))
    for c in out["codes"]:
        print(c["hash"][:12], "t=", c["t_private_pairs"], "srcs=", len(c["sources"]), c["sources"][:2])


if __name__ == "__main__":
    main()
