#!/usr/bin/env python3
"""p76_lib.py -- Phase80 Pod E w1 search library (D7721 baseline).

Thin overlay on the copied Phase74 w1 p74_lib (which builds on n21_lib,
tensor_lib, search_util, p73_lib and the C++ order evaluator compiled from
order_eval.cpp).  Only the baseline record constants are replaced with the
CURRENT Phase77 n21 D7721 record (RREF pivots [0,1,2,3,4,7,11], bad 0/823542).
"""
from __future__ import annotations

import numpy as np

from p74_lib import *  # noqa: F401,F403
import p74_lib as _base

ORDERED_BASELINE = np.array([
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
], dtype=np.int64)
BASELINE_PIVOTS = (0, 1, 2, 3, 4, 7, 11)

BASE_RPHI = 0.9468978101681209
BASE_R2 = 0.6035790071966929
BASE_RJ = 0.4161688672918826
BASE_RFULL = -0.46817531913866617
BASE_EA = 7.4952505068511135
BASE_TARGET = 4.4136727443008965
BASE_CFULL = 0.019341592981391726
BASE_Z = 7.832192218161073
BASE_D = 7721
