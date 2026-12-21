#!/usr/bin/env python3
"""Round-2 data helpers: canonical PS d=10 witness (M=134753) and canonical
d5 gadget data (from the public Polak-Schrijver / BPZ base, decoded by
prior w09 and copied locally as input_base_data.json)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load_witness():
    with open(HERE / "input_witness_d10_M134753.json", "r", encoding="utf-8") as f:
        w = json.load(f)
    pts = [tuple(int(v) for v in p) for p in w["points"]]
    return w, pts


def load_base():
    with open(HERE / "input_base_data.json", "r", encoding="utf-8") as f:
        d = json.load(f)
    tup = lambda L: [tuple(int(v) for v in p) for p in L]
    out = {
        "I": tup(d["canonical_PS_I5"]),
        "B": tup(d["B5"]),
        "R": tup(d["R5_centers"]),
        "PH": tup(d["PH5"]),
        "PV": tup(d["PV5"]),
        "X0": tup(d["X05"]),
        "XH": tup(d["XH5"]),
        "XV": tup(d["XV5"]),
        "X": tup(d["X5"]),
    }
    out["private_pairs"] = d["private_pairs"]
    return out


def canonical_blocks(bd=None):
    if bd is None:
        bd = load_base()
    B, R, PH, PV = bd["B"], bd["R"], bd["PH"], bd["PV"]
    X0, XH, XV = bd["X0"], bd["XH"], bd["XV"]
    return {
        "B1xB2": (B, B),
        "R1xX20": (R, X0),
        "PH1xX2H": (PH, XH),
        "PV1xX2V": (PV, XV),
        "X10xR2": (X0, R),
        "X1HxP2V": (XH, PV),
        "X1VxP2H": (XV, PH),
    }


def materialize_blocks(blocks):
    pts = []
    for A, C in blocks.values():
        for a in A:
            for c in C:
                pts.append(a + c)
    return pts


def fibres_over(points, outer=0):
    """outer=0: key = first 5 coords (x), inner = last 5 (y).
    outer=1: key = last 5 coords (y), inner = first 5 (x)."""
    fib = {}
    if outer == 0:
        for p in points:
            fib.setdefault(tuple(p[:5]), set()).add(tuple(p[5:]))
    else:
        for p in points:
            fib.setdefault(tuple(p[5:]), set()).add(tuple(p[:5]))
    return fib
