#!/usr/bin/env python3
"""ctypes wrapper for libordereval.dylib (generic ternary kernel order eval)."""
from __future__ import annotations
import ctypes
from pathlib import Path
import numpy as np

_LIB = ctypes.CDLL(str(Path(__file__).resolve().parent / "libordereval.dylib"))
_LIB.eval_rphi.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int, ctypes.c_int,
                           ctypes.c_void_p, ctypes.c_double]
_LIB.eval_rphi.restype = ctypes.c_double
_LIB.eval_order.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int, ctypes.c_int,
                            ctypes.c_void_p, ctypes.c_double, ctypes.c_int,
                            ctypes.c_void_p, ctypes.c_void_p]
_LIB.eval_order.restype = ctypes.c_double
_LIB.eval_levels.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int, ctypes.c_int,
                             ctypes.c_void_p, ctypes.c_void_p]
_LIB.eval_levels.restype = ctypes.c_double


_LIB.eval_rphi_depth.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int, ctypes.c_int,
                                 ctypes.c_void_p, ctypes.c_double, ctypes.c_void_p]
_LIB.eval_rphi_depth.restype = ctypes.c_double


class FastEval:
    def __init__(self, D, wt, target=None, w=None):
        import tensor_lib as TL
        self.D = np.asarray(D)
        if np.any(self.D < 0):
            ternary = (self.D + 1).astype(np.uint8)
        else:
            ternary = np.where(self.D == 6, 2, self.D).astype(np.uint8)
        self.tern = np.ascontiguousarray(ternary)
        self.m, self.n = self.tern.shape
        wt = np.asarray(wt, dtype=np.int64)
        if w is None:
            w = TL.u1 ** wt.astype(np.float64)
        self.w = np.asarray(w, dtype=np.float64)
        self.Z = float(self.w.sum())
        self.r = np.ascontiguousarray(self.w / self.Z)
        self.Ea = float(np.sum(self.r * wt))
        self.target = self.Ea * TL.ln1u if target is None else float(target)
        self._ptrD = self.tern.ctypes.data
        self._ptrr = self.r.ctypes.data

    def __call__(self, order):
        o = np.ascontiguousarray(order, dtype=np.int32)
        return _LIB.eval_rphi(self._ptrD, self._ptrr, self.m, self.n,
                              o.ctypes.data, self.target)

    def eval_depth(self, order):
        o = np.ascontiguousarray(order, dtype=np.int32)
        dep = ctypes.c_int(0)
        v = _LIB.eval_rphi_depth(self._ptrD, self._ptrr, self.m, self.n,
                                 o.ctypes.data, self.target, ctypes.byref(dep))
        return v, dep.value

    def eval_full(self, order):
        o = np.ascontiguousarray(order, dtype=np.int32)
        lev = np.zeros(3 * self.n, dtype=np.float64)
        r2buf = ctypes.c_double(0.0)
        ephi = _LIB.eval_order(self._ptrD, self._ptrr, self.m, self.n,
                               o.ctypes.data, self.target, 1,
                               ctypes.byref(r2buf), lev.ctypes.data)
        phi = lev[:self.n].copy()
        neg = lev[self.n:2 * self.n].copy()
        ec = lev[2 * self.n:].copy()
        Rphi = ephi - self.target
        R2 = float(r2buf.value)
        # R_J and Rfull require separate pass via python for accuracy
        return {"R_phi": Rphi, "R2": R2, "phi": phi, "neg": neg, "EC": ec}


if __name__ == "__main__":
    import sys, time
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import n21_lib as L
    K21 = np.array([
    [1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
    [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
    [0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
    [0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
    [0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
    [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]], dtype=np.int64)
    D, wt = L.buildD(K21)
    fe = FastEval(D, wt)
    o = list(range(21))
    print('baseline', fe(o), 'target', fe.target)
    t0=time.time(); N=5000
    for _ in range(N):
        fe(o)
    dt=time.time()-t0
    print('per eval ms', dt/N*1000, 'evals/s', N/dt)
