#!/usr/bin/env python3
"""Load the w07 gadget from the local input copy and materialize its Gao d=10
binary product (134705 points in Z7^10)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load_gadget():
    with open(HERE / "input_gadget_w07.json", "r", encoding="utf-8") as f:
        return json.load(f)


def load_blocks():
    g = load_gadget()
    tup = lambda L: [tuple(p) for p in L]
    I = tup(g["I"])
    R = tup(g["R"])
    PH = tup(g["P_H"])
    PV = tup(g["P_V"])
    X0 = tup(g["X0"])
    XH = tup(g["XH"])
    XV = tup(g["XV"])
    Rset = set(R)
    B = [p for p in I if p not in Rset]
    blocks = {
        "B1xB2": (B, B),
        "R1xX20": (R, X0),
        "PH1xX2H": (PH, XH),
        "PV1xX2V": (PV, XV),
        "X10xR2": (X0, R),
        "X1HxP2V": (XH, PV),
        "X1VxP2H": (XV, PH),
    }
    return blocks


def materialize(blocks=None):
    if blocks is None:
        blocks = load_blocks()
    pts = []
    for A, C in blocks.values():
        for a in A:
            for c in C:
                pts.append(a + c)
    return pts


def fibres_over(points, outer=0):
    """outer=0: key = first 5 coords, inner = last 5.
    outer=1: key = last 5 coords, inner = first 5."""
    fib = {}
    if outer == 0:
        for p in points:
            fib.setdefault(tuple(p[:5]), set()).add(tuple(p[5:]))
    else:
        for p in points:
            fib.setdefault(tuple(p[5:]), set()).add(tuple(p[:5]))
    return fib
