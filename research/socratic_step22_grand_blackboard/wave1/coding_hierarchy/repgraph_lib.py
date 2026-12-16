"""repgraph_lib.py -- finite-group representation-graph (moving-subspace) machinery.

Implements OpenAI ten-proofs Ch.2 Prop 4.1 / Thm 4.2 and the honeycomb
Profile-Optimized Representation-Graph Bound (Gay-Jeronimo-Liu Thm 2.1)
for the cyclic/dihedral C_m^n setting.
"""
from __future__ import annotations
import itertools
import numpy as np


# ----------------------------- linear algebra helpers ------------------------
def nullspace(A, tol=1e-9):
    """orthonormal basis of the nullspace of A (rows x cols)."""
    if A.size == 0:
        return np.zeros((A.shape[1], 0))
    u, s, vh = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s > tol * max(1.0, s.max() if s.size else 1.0)))
    return vh[r:].T.conj()


def isometric_embedding(T, tol=1e-10):
    """Turn an injective map T: E -> V (columns = images of basis) into an isometry."""
    G = T.conj().T @ T
    w, U = np.linalg.eigh((G + G.conj().T) / 2)
    w = np.maximum(w, 0.0)
    # invert on the nonzero block
    keep = w > tol * max(1.0, w.max())
    w_inv = np.zeros_like(w)
    w_inv[keep] = 1.0 / np.sqrt(w[keep])
    return T @ (U * w_inv) @ U.conj().T


def hom_basis(rhoK, sigK, dE, dV):
    """Basis (list of dV x dE matrices) of Hom_K(E, V):
       T rhoK(h) = sigK(h) T for all h.  rhoK: list of dxd, sigK: list of DxD."""
    n = dV * dE
    rows = []
    for A, B in zip(rhoK, sigK):
        # vec convention: vec(T) stacks columns -> vec(T rho) = (rho^T kron I) vec(T)
        M = np.kron(A.T, np.eye(dV)) - np.kron(np.eye(dE), B)
        rows.append(M)
    if not rows:
        return [np.eye(dV)[:, :dE]] if dV >= dE else []
    M = np.vstack(rows)
    Nb = nullspace(M)
    out = []
    for j in range(Nb.shape[1]):
        T = Nb[:, j].reshape(dV, dE, order="F")
        out.append(T)
    return out


def split_irrep_dims(dims):
    return list(dims)


# ----------------------------- D_m group ------------------------------------
class DihedralGroup:
    """D_m = <r,s | r^m=s^2=1, srs=r^-1>, elements (a,b): x -> (-1)^b x + a on Z_m."""
    def __init__(self, m):
        self.m = m
        self.elems = [(a, b) for a in range(m) for b in range(2)]
        self.index = {e: i for i, e in enumerate(self.elems)}
        self.n = len(self.elems)
        self.mult = np.zeros((self.n, self.n), dtype=int)
        for i, x in enumerate(self.elems):
            for j, y in enumerate(self.elems):
                self.mult[i, j] = self.index[self.mul(x, y)]
        self.id = self.index[(0, 0)]

    def mul(self, x, y):
        a, b = x
        c, d = y
        return ((a + ((-1) ** b) * c) % self.m, b ^ d)

    def inv(self, x):
        for y in self.elems:
            if self.mul(x, y) == (0, 0):
                return y
        raise ValueError

    def act(self, x, pt):
        a, b = x
        return ((-1) ** b * pt + a) % self.m

    def irreps(self):
        """dict name -> list of matrices (aligned with self.elems)."""
        m = self.m
        out = {}
        out["triv"] = [np.array([[1.0]]) for _ in self.elems]
        out["sign"] = [np.array([[(-1.0) ** b]]) for (a, b) in self.elems]
        for k in range(1, (m - 1) // 2 + 1):
            th = 2 * np.pi * k / m
            R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
            S = np.diag([1.0, -1.0])
            mats = [np.linalg.matrix_power(R, a) @ np.linalg.matrix_power(S, b) for (a, b) in self.elems]
            out[f"V{k}"] = mats
        return out

    def irrep_dims(self):
        return {"triv": 1, "sign": 1, **{f"V{k}": 2 for k in range(1, (self.m - 1) // 2 + 1)}}


class Subgroup:
    """A subgroup represented by a list of indices into a parent group."""
    def __init__(self, parent, idxs):
        self.parent = parent
        self.idxs = list(idxs)
        self.n = len(self.idxs)
        self.pos = {g: i for i, g in enumerate(self.idxs)}
        self.mult = np.zeros((self.n, self.n), dtype=int)
        for i, gi in enumerate(self.idxs):
            for j, gj in enumerate(self.idxs):
                self.mult[i, j] = self.pos[parent.mult[gi, gj]]

    def restrict_rep(self, rep_mats):
        """Restrict a list of parent matrices to subgroup elements (list aligned with self.idxs)."""
        return [rep_mats[i] for i in self.idxs]

    def irreps_from(self, irreps_dict):
        out = {}
        for name, mats in irreps_dict.items():
            out[name] = self.restrict_rep(mats)
        return out


def char_inner(mats, reps):
    """<chi_mats, chi_reps> over the group (lists aligned)."""
    return float(np.real(np.mean([np.trace(A).conj() * np.trace(B) for A, B in zip(reps, mats)])))


def hom_dim_character(rep_K_triv, rep_V_mats, K_idx=None):
    pass