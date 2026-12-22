#!/usr/bin/env python3
"""p77_lib.py -- Phase77 Pod E w2 search library.

Thin overlay on the copied Phase74 w1 p74_lib (which builds on n21_lib,
tensor_lib, search_util, p73_lib and the C++ order evaluator compiled from
order_eval.cpp).  Baseline constants are the Phase77 preferred w1-stateK
n21 D7633 record (canonical RREF, pivots [0,1,2,3,4,5,13], bad 0/823542).
"""
from __future__ import annotations

import numpy as np

from p74_lib import *  # noqa: F401,F403
import p74_lib as _base

# Phase77 brief preferred w1-stateK = phase76 w1 state_order1.json best
# (canonical RREF, rank7, pivots [0,1,2,3,4,5,13], hitting bad 0/823542, D7633)
ORDERED_BASELINE = np.array([
    [1, 0, 0, 0, 0, 0, 3, 0, 2, 0, 4, 1, 5, 0, 1, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 3, 0, 0, 6, 0, 0, 3, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 3],
    [0, 0, 0, 1, 0, 0, 0, 4, 0, 3, 0, 0, 0, 0, 6, 2, 0, 6, 0, 1, 4],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 2, 2, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 3, 0, 0, 0],
], dtype=np.int64)
BASELINE_PIVOTS = (0, 1, 2, 3, 4, 5, 13)

BASE_RPHI = 0.9594114929005713
BASE_R2 = 0.6098371161027787
BASE_RJ = 0.43516182021390915
BASE_RFULL = -0.49414349013438263
BASE_EA = 7.5394859840172535
BASE_TARGET = 4.439721362652061
BASE_CFULL = 0.019340037063971798
BASE_Z = 7.832192218161073
BASE_D = 7633
