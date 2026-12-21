#!/usr/bin/env python3
"""Shared paths/loaders for qd-p2-w02 (write ONLY under this agent dir).

Read-only inputs are the prior campaign (`2026-12-21_144agent-lower-and-
quantum-breakthrough`, round2 pod4_lower_round2) and the older npa2_sdp.py
from `2026-12-20_alpha-star-c7-sq-close/checks/`.  Nothing here writes outside
the local agent directory.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
SEEDS = OUT / "seeds"
SEEDS.mkdir(parents=True, exist_ok=True)

CAMPAIGN = AGENT.parents[4]
EXP = CAMPAIGN.parent
REPO = EXP.parents[1]

PRIOR = (REPO / "research/08_open_exploration/"
         "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2")
PRIOR_R1 = (REPO / "research/08_open_exploration/"
            "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha")
OLD_NPA2 = (REPO / "research/08_open_exploration/"
            "2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py")
BASE_JSON = (PRIOR_R1 / "upper/agents/lq-p4u-w08/outputs/"
             "baseline_m11_x_p0.0005.json")
COMMON = PRIOR / "common/c7sq.py"


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


c7sq = load_module("c7sq_prior", COMMON)
M = c7sq.M
NV = c7sq.NV
VERT = c7sq.VERT
N = c7sq.N


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    return path


def save_npz(path, **arrays):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **arrays)
    return path
