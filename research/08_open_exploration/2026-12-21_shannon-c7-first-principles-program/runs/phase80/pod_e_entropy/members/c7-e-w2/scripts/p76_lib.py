#!/usr/bin/env python3
"""p77_lib.py -- Phase77 Pod E w2 search library.

Thin overlay on the copied Phase74 w1 p74_lib (which builds on n21_lib,
tensor_lib, search_util, p73_lib and the C++ order evaluator compiled from
order_eval.cpp).  Only the baseline record constants are replaced with the
CURRENT Phase77 n21 D7633 record (RREF pivots [0,1,2,3,4,5,13], bad 0/823542).
"""
from __future__ import annotations

import numpy as np

from p74_lib import *  # noqa: F401,F403
import p74_lib as _base

ORDERED_BASELINE = np.array([
    [1, 0, 0, 0, 0, 0, 3, 0, 5, 0, 0, 5, 0, 0, 5, 0, 0, 4, 4, 1, 0],
    [0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 3, 3, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 3],
    [0, 0, 0, 1, 0, 0, 0, 4, 0, 3, 0, 0, 2, 0, 1, 0, 1, 0, 3, 0, 3],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 3, 0, 0],
], dtype=np.int64)
BASELINE_PIVOTS = (0, 1, 2, 3, 4, 5, 10)

BASE_RPHI = 0.9594114929005704
BASE_R2 = 0.6098371161027778
BASE_RJ = 0.43527607750535324
BASE_RFULL = -0.4941434901343831
BASE_EA = 7.5394859840172535
BASE_TARGET = 4.439721362652061
BASE_CFULL = 0.019340037063971794
BASE_Z = 7.832192218161072
BASE_D = 7633
