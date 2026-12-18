"""Track P common definitions: baseR5 letter graph H_6 = pentagon B-A-V-H-D-B + pendant N on B.
Letter codes: B=0 A=1 V=2 H=3 D=4 (pentagon i ~ i+-1 mod 5), N=5 (adjacent only to B=0).
Weights (baseR5): w = [359, 19, 8, 8, 26, 322].  Core Q = pentagon (37,19,8,8,26).
"""
import itertools, math

LET = "BAVHDN"
W = [359, 19, 8, 8, 26, 322]
WQ = [37, 19, 8, 8, 26]
NPEND = 322
TARGET = 367.549380  # C23^5 (3.2588407547461085**5 = 367.54938...)


def adj(a, b):
    """True iff letters a,b are adjacent-or-equal (confusable) in H_6."""
    if a == b:
        return True
    if a == 5 or b == 5:
        return (a == 0 or b == 0)
    return (a - b) % 5 in (1, 4)


CONF = [[adj(a, b) for b in range(6)] for a in range(6)]


def word_w(x, w=W):
    return math.prod(w[a] for a in x)


def to_str(x):
    return "".join(LET[a] for a in x)


def from_str(s):
    return tuple(LET.index(c) for c in s)
