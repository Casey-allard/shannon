#!/usr/bin/env python3
"""Round-2 W06 helpers: paths and shared common/c7sq.py loader (read-only)."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent          # .../agents/lq-p4l-w06/scripts
AGENT = HERE.parent                              # .../agents/lq-p4l-w06
ROUND2 = AGENT.parents[1]                        # .../pod4_lower_round2
CAMPAIGN = ROUND2.parents[2]                     # .../2026-12-21_...
EXP = CAMPAIGN.parent                            # .../08_open_exploration
REPO = EXP.parent.parent                         # repo root (research/..)
COMMON = ROUND2 / "common" / "c7sq.py"
OUT = AGENT / "outputs"
ARRAYS = OUT / "arrays"
OLD_NPA2 = EXP / "2026-12-20_alpha-star-c7-sq-close" / "checks" / "npa2_sdp.py"
INPUT_JSON = OUT / "inputs" / "baseline_m11_x_p0.0005.json"


def load_c7sq():
    spec = importlib.util.spec_from_file_location("c7sq_r2", str(COMMON))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


c7sq = load_c7sq()
M = c7sq.M
NV = c7sq.NV
VERT = c7sq.VERT
N = c7sq.N


def load_npa2():
    spec = importlib.util.spec_from_file_location("npa2_sdp_old", str(OLD_NPA2))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write_json(name, obj):
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / name
    with open(p, "w") as f:
        json.dump(obj, f, indent=2)
    return p
