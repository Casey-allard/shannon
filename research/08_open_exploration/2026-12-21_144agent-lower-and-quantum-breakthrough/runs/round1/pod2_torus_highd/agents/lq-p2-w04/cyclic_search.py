#!/usr/bin/env python3
"""Cyclic-subgroup lattice search in d=8.

R = <g> <= (Z/MZ)^8 cyclic of order M (g generates).  Condition:
  for all k=1..M-1:  max_i cyc_M(k g_i) >= 2M/7,  cyc_M(x)=min(x,M-x).
Normalize g_1=1 when a unit coordinate exists.  Then it suffices to hit all
k in S = {k: 7*cyc_M(k) < 2M}: choose a_2..a_8 in Z/M with for each k in S
some i with 7*cyc_M(a_i k) >= 2M.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np


def build_S(M):
    k = np.arange(M, dtype=np.int64)
    cyc = np.minimum(k, M - k)
    S = (7 * cyc < 2 * M)  # includes 0: mapped value 0 is bad
    return S


def initial_U(M, S=None):
    if S is None:
        S = build_S(M)
    U = np.nonzero(S)[0].astype(np.int64)
    return U[U != 0]


def greedy(M, verbose=True):
    S = build_S(M)
    U = initial_U(M, S)
    A = [1]
    trace = []
    for step in range(7):
        if len(U) == 0:
            break
        best = None
        bestcnt = len(U)
        chunk = 128
        for lo in range(1, M, chunk):
            hi = min(lo + chunk, M)
            aa = np.arange(lo, hi, dtype=np.int64)[:, None]
            mapped = (aa * U[None, :]) % M
            bad = S[mapped].sum(axis=1)
            j = int(np.argmin(bad))
            if int(bad[j]) < bestcnt:
                bestcnt = int(bad[j])
                best = lo + j
        if best is None:
            break
        A.append(best)
        U = U[S[(best * U) % M]]
        trace.append({"step": step, "a": int(best), "uncovered": int(len(U))})
        if verbose:
            print("  greedy step", step, "a=", best, "uncovered=", len(U), flush=True)
    return A, U, trace


def uncovered_for(M, A, S=None):
    if S is None:
        S = build_S(M)
    U = initial_U(M, S)
    for a in A[1:]:
        U = U[S[(a * U) % M]]
        if len(U) == 0:
            break
    return U


def best_replacement(M, A, pos, S, U_other, candidate_a=None):
    """Given other multipliers U_other = uncovered after applying A except pos,
    choose a to minimize |U_other & B_a|."""
    a_candidates = candidate_a if candidate_a is not None else np.arange(1, M)
    best = None
    bestcnt = len(U_other)
    chunk = 256
    for lo in range(0, len(a_candidates), chunk):
        aa = a_candidates[lo:lo + chunk][:, None]
        mapped = (aa * U_other[None, :]) % M
        bad = S[mapped].sum(axis=1)
        j = int(np.argmin(bad))
        if int(bad[j]) < bestcnt:
            bestcnt = int(bad[j])
            best = int(a_candidates[lo + j])
    return best, bestcnt


def local_search(M, A=None, max_sweeps=40, verbose=True):
    S = build_S(M)
    if A is None:
        A, U, trace = greedy(M, verbose=verbose)
    else:
        A = list(A)
    A = A[:8]
    while len(A) < 8:
        A.append(1)
    # recompute uncovered
    def unc(A):
        U = initial_U(M, S)
        for a in A[1:]:
            if len(U) == 0:
                break
            U = U[S[(a * U) % M]]
        return U
    U = unc(A)
    best = list(A)
    for sweep in range(max_sweeps):
        improved = False
        for pos in range(1, 8):
            others = [A[i] for i in range(8) if i != pos]
            Uo = unc(others)
            a_new, cnt = best_replacement(M, A, pos, S, Uo)
            cur = len(U) if a_new is not None else 0
            # current uncovered with A:
            if len(U) > 0 and a_new is not None:
                if cnt < len(U):
                    A[pos] = a_new
                    U = unc(A)
                    improved = True
                    if verbose:
                        print("  sweep", sweep, "pos", pos, "a->", a_new, "unc", len(U), flush=True)
                    if len(U) == 0:
                        return A, U
        if not improved:
            break
        if verbose:
            print("  sweep", sweep, "end uncovered", len(U), flush=True)
    return A, U


if __name__ == "__main__":
    Ms = [int(x) for x in sys.argv[1:]] or [14000]
    for M in Ms:
        t0 = time.time()
        print("M=", M, flush=True)
        A, U = local_search(M, verbose=True)
        print("M=", M, "A=", A, "uncovered", len(U), "time %.1f" % (time.time() - t0), flush=True)
        if len(U) > 0:
            print("  sample uncovered", U[:20].tolist(), flush=True)
