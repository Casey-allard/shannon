#!/opt/homebrew/opt/python@3.15/bin/python3
"""Standalone double-verifier & Gate v8 counterexample library index for r2_p4_w17..w26.

Verifies every explicit witness saved under:
    runs/round2_agy/pod4_witness/r2_p4_w17 .. r2_p4_w26
using TWO independent exact zero-conflict algorithms:
  (A) Exact Python big-int coordinate/adjacency bitmasks.
  (B) Exact vectorized NumPy chunked all-pairs Lee distance (for C_q^{boxtimes d})
      or dense upper-triangle adjacency submatrix (for general graphs).

Also independently checks:
  - Built-in adversarial self-tests (positive + injected conflict/duplicate/
    out-of-range/bad-cohomomorphism mutations).
  - Canonical graph adjacency matrix agreement (exact np.array_equal against
    first-principles constructors) for Gate v8 primary graphs.
  - Strongly regular graph parameters SRG(27, 10, 1, 5) for G_27 and all 72
    maximum independent sets of size 6.
  - Strong-product witnesses and diagonal independent set in C_7 x (Cbar_7 sqcup K_1).
  - Co-homomorphism maps G <= H (i.e. hom Gbar -> Hbar).
  - Exact big-endian base-7 ID file decoding & set-equality against coords file
    for p4_w09's d=7 M=3,674 witness (r2_p4_w23).
  - SHA-256 of raw file bytes and canonical sorted coordinates for provenance.
  - Writes gate_v8_ce_index.json inside r2_p4_w27/ and prints the same JSON to stdout.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

AGENT_ID = "r2_p4_w27"
POD_NAME = "pod4_witness"
TARGET_WORKERS = [f"r2_p4_w{i:02d}" for i in range(17, 27)]

THIS_DIR = Path(__file__).resolve().parent
POD_DIR = THIS_DIR.parent
REPO_ROOT = Path(__file__).resolve().parents[7]
INDEX_OUT = THIS_DIR / "gate_v8_ce_index.json"

SKIP_FILENAMES = {
    "submission.json",
    "manifest.json",
    "gate_result.json",
    "README.md",
    "captured_output.txt",
    "gate_v8_ce_index.json",
    "notes.md",
    "summary.md",
}
SKIP_SUFFIXES = {
    ".py", ".c", ".cpp", ".h", ".hpp", ".cc", ".sh", ".log",
    ".md", ".lean", ".o", ".so", ".pyc", ".out", ".bin", ".exe", ".csv",
}

EXPECTED_GATE_V8_LIBRARY = [
    "K_2",
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P_3",
    "C_4",
    "P_6",
    "C_5",
    "C_7",
    "Cbar_7",
    "C_9",
    "Cbar_9",
    "C_11",
    "C_13",
    "Pet",
    "Petbar",
    "C5_sq",
    "C7_sq",
    "C9_sq",
    "C11_sq",
    "C13_sq",
    "C15_sq",
    "C7_x_Cbar7",
    "Cbar7_sqcup_K1",
    "Paley17",
    "G27",
]

# Reference alpha values (used only to check whether verified witnesses attain the benchmark).
KNOWN_TARGETS: dict[str, dict[str, Any]] = {
    "K_2": {"alpha": 1},
    "Kbar_2": {"alpha": 2},
    "Kbar_3": {"alpha": 3},
    "Kbar_4": {"alpha": 4},
    "P_3": {"alpha": 2},
    "C_4": {"alpha": 2},
    "P_6": {"alpha": 3},
    "C_5": {"alpha": 2},
    "C5_sq": {"alpha": 5},
    "C_7": {"alpha": 3},
    "Cbar_7": {"alpha": 2},
    "C7_sq": {"alpha": 10},
    "C_9": {"alpha": 4},
    "Cbar_9": {"alpha": 2},
    "C9_sq": {"alpha": 18},
    "C_11": {"alpha": 5},
    "C11_sq": {"alpha": 27},
    "C_13": {"alpha": 6},
    "C13_sq": {"alpha": 39},
    "C15_sq": {"alpha": 52},
    "Pet": {"alpha": 4},
    "Petbar": {"alpha": 2},
    "Cbar7_sqcup_K1": {"alpha": 3},
    "Paley17": {"alpha": 3},
    "C7_x_Cbar7": {"alpha": 7},
    "G27": {"alpha": 6},
}


# ---------------------------------------------------------------------------
# Hashing & First-Principles Graph Constructors
# ---------------------------------------------------------------------------

def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_coords(pts: list[tuple[int, ...]]) -> str:
    canon = "\n".join(" ".join(str(c) for c in row) for row in sorted(pts)).encode("ascii")
    return sha256_bytes(canon)


def sha256_vertex_subset(vs: list[int]) -> str:
    canon = " ".join(str(v) for v in sorted(vs)).encode("ascii")
    return sha256_bytes(canon)


def build_cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(n):
        A[i, (i - 1) % n] = 1
        A[i, (i + 1) % n] = 1
    return A


def build_path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def complement_adj(A: np.ndarray) -> np.ndarray:
    C = (1 - A).astype(np.uint8)
    np.fill_diagonal(C, 0)
    return C


def strong_product_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    IA = np.eye(n, dtype=np.uint8)
    IB = np.eye(m, dtype=np.uint8)
    P = np.kron(A + IA, B + IB) - np.eye(n * m, dtype=np.uint8)
    return (P > 0).astype(np.uint8)


def disjoint_union_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    U = np.zeros((n + m, n + m), dtype=np.uint8)
    U[:n, :n] = A
    U[n:, n:] = B
    return U


def build_petersen_adj() -> np.ndarray:
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(pairs)
    A = np.zeros((n, n), dtype=np.uint8)
    for a in range(n):
        sa = set(pairs[a])
        for b in range(a + 1, n):
            if sa.isdisjoint(pairs[b]):
                A[a, b] = 1
                A[b, a] = 1
    return A


def build_paley_adj(p: int) -> np.ndarray:
    qr = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=np.uint8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr:
                A[i, j] = 1
    return A


def normalize_graph_name(raw: str) -> str:
    s = raw.strip()
    sl = (
        s.lower()
        .replace("-", "_")
        .replace(" ", "_")
        .replace("boxtimes", "x")
        .replace("⊠", "x")
        .replace("⊔", "sqcup")
        .replace("^", "_")
    )
    if "paley" in sl and "17" in sl:
        return "Paley17"
    if ("cbar7" in sl or "cbar_7" in sl) and ("k1" in sl or "k_1" in sl or "sqcup" in sl):
        return "Cbar7_sqcup_K1"
    if ("c5" in sl or "c_5" in sl) and ("k1" in sl or "k_1" in sl or "sqcup" in sl):
        return "C5_sqcup_K1"
    if "petbar" in sl or "pet_bar" in sl or "petersen_comp" in sl or "petersen_bar" in sl or "comp_pet" in sl:
        return "Petbar"
    if re.search(r"(^|_)pet(ersen)?($|_)", sl) and "bar" not in sl:
        return "Pet"
    if "c7" in sl and "cbar7" in sl:
        return "C7_x_Cbar7"
    if "g27" in sl or "g_27" in sl or "haemers27" in sl or "schlafli" in sl or "schläfli" in sl:
        return "G27"
    # Cycle squares BEFORE single cycles (fixes C_9^2 -> C9_sq instead of C_9!).
    m_sq = re.fullmatch(r"_?c_?(\d+)_?(?:sq|2|x_?c_?\1)_?", sl)
    if m_sq:
        return f"C{m_sq.group(1)}_sq"
    if re.search(r"c_?15.*(?:sq|_2$|x2)", sl):
        return "C15_sq"
    if re.search(r"c_?13.*(?:sq|_2$|x2)", sl):
        return "C13_sq"
    if re.search(r"c_?11.*(?:sq|_2$|x2)", sl):
        return "C11_sq"
    if re.search(r"c_?9.*(?:sq|_2$|x2)", sl) and "bar" not in sl:
        return "C9_sq"
    if re.search(r"c_?7.*(?:sq|_2$|x2)", sl) and "bar" not in sl:
        return "C7_sq"
    if re.search(r"c_?5.*(?:sq|_2$|x2)", sl) and "bar" not in sl:
        return "C5_sq"
    if re.fullmatch(r"cbar_?9", sl) or sl == "c_bar_9":
        return "Cbar_9"
    if re.fullmatch(r"cbar_?7", sl) or sl == "c_bar_7":
        return "Cbar_7"
    if re.fullmatch(r"kbar_?4", sl):
        return "Kbar_4"
    if re.fullmatch(r"kbar_?3", sl):
        return "Kbar_3"
    if re.fullmatch(r"kbar_?2", sl):
        return "Kbar_2"
    if re.fullmatch(r"k_?2", sl):
        return "K_2"
    if re.fullmatch(r"k_?1", sl):
        return "K_1"
    if re.fullmatch(r"p_?6", sl):
        return "P_6"
    if re.fullmatch(r"p_?3", sl):
        return "P_3"
    if re.fullmatch(r"c_?4", sl):
        return "C_4"
    if re.fullmatch(r"c_?15", sl):
        return "C_15"
    if re.fullmatch(r"c_?13", sl):
        return "C_13"
    if re.fullmatch(r"c_?11", sl):
        return "C_11"
    if re.fullmatch(r"c_?9", sl):
        return "C_9"
    if re.fullmatch(r"c_?7", sl):
        return "C_7"
    if re.fullmatch(r"c_?5", sl):
        return "C_5"
    return s


def build_canonical_graph(name: str) -> tuple[str, np.ndarray] | None:
    key = normalize_graph_name(name)
    if key == "K_1":
        return key, np.zeros((1, 1), dtype=np.uint8)
    if key == "K_2":
        return key, complement_adj(np.zeros((2, 2), dtype=np.uint8))
    if key == "Kbar_2":
        return key, np.zeros((2, 2), dtype=np.uint8)
    if key == "Kbar_3":
        return key, np.zeros((3, 3), dtype=np.uint8)
    if key == "Kbar_4":
        return key, np.zeros((4, 4), dtype=np.uint8)
    if key == "P_3":
        return key, build_path_adj(3)
    if key == "C_4":
        return key, build_cycle_adj(4)
    if key == "P_6":
        return key, build_path_adj(6)
    if key == "C_5":
        return key, build_cycle_adj(5)
    if key == "C_7":
        return key, build_cycle_adj(7)
    if key == "Cbar_7":
        return key, complement_adj(build_cycle_adj(7))
    if key == "C_9":
        return key, build_cycle_adj(9)
    if key == "Cbar_9":
        return key, complement_adj(build_cycle_adj(9))
    if key == "C_11":
        return key, build_cycle_adj(11)
    if key == "C_13":
        return key, build_cycle_adj(13)
    if key == "C_15":
        return key, build_cycle_adj(15)
    if key == "Pet":
        return key, build_petersen_adj()
    if key == "Petbar":
        return key, complement_adj(build_petersen_adj())
    if key == "C5_sq":
        c = build_cycle_adj(5)
        return key, strong_product_adj(c, c)
    if key == "C7_sq":
        c = build_cycle_adj(7)
        return key, strong_product_adj(c, c)
    if key == "C9_sq":
        c = build_cycle_adj(9)
        return key, strong_product_adj(c, c)
    if key == "C11_sq":
        c = build_cycle_adj(11)
        return key, strong_product_adj(c, c)
    if key == "C13_sq":
        c = build_cycle_adj(13)
        return key, strong_product_adj(c, c)
    if key == "C15_sq":
        c = build_cycle_adj(15)
        return key, strong_product_adj(c, c)
    if key == "C7_x_Cbar7":
        c7 = build_cycle_adj(7)
        return key, strong_product_adj(c7, complement_adj(c7))
    if key == "Cbar7_sqcup_K1":
        return key, disjoint_union_adj(complement_adj(build_cycle_adj(7)), np.zeros((1, 1), dtype=np.uint8))
    if key == "C5_sqcup_K1":
        return key, disjoint_union_adj(build_cycle_adj(5), np.zeros((1, 1), dtype=np.uint8))
    if key == "Paley17":
        return key, build_paley_adj(17)
    return None


def verify_srg_params(adj: np.ndarray) -> dict[str, Any]:
    n = int(adj.shape[0])
    sym_ok = bool(adj.ndim == 2 and adj.shape[0] == adj.shape[1] and np.array_equal(adj, adj.T))
    diag_zero = bool(np.all(np.diag(adj) == 0))
    if not (sym_ok and diag_zero):
        return {"ok": False, "sym_ok": sym_ok, "diag_zero": diag_zero}
    degs = sorted({int(x) for x in adj.sum(axis=1).tolist()})
    A2 = adj.astype(np.int64) @ adj.astype(np.int64)
    lam_vals = sorted({int(A2[i, j]) for i in range(n) for j in range(i + 1, n) if adj[i, j] == 1})
    mu_vals = sorted({int(A2[i, j]) for i in range(n) for j in range(i + 1, n) if adj[i, j] == 0})
    is_srg = len(degs) == 1 and len(lam_vals) == 1 and len(mu_vals) == 1
    return {
        "ok": is_srg,
        "parameters": [n, degs[0], lam_vals[0], mu_vals[0]] if is_srg else None,
        "num_edges": int(np.count_nonzero(np.triu(adj, k=1))),
        "degrees": degs,
        "lambda": lam_vals,
        "mu": mu_vals,
    }


# ---------------------------------------------------------------------------
# Dual Exact Independent-Set Verifiers: Cycle Powers C_q^{boxtimes d}
# ---------------------------------------------------------------------------

def verify_cycle_method_a_bitmask(pts: list[tuple[int, ...]], q: int, d: int) -> dict[str, Any]:
    """Method A: exact Python big-int coordinate bitmasks over Z_q^d."""
    n = len(pts)
    bad_dim = sum(1 for p in pts if len(p) != d)
    bad_range = sum(
        1 for p in pts
        if len(p) != d or any(not isinstance(c, int) or isinstance(c, bool) or c < 0 or c >= q for c in p)
    )
    if bad_dim > 0 or bad_range > 0:
        return {
            "method": "bitmask_zq_d",
            "parsed": n,
            "unique": -1,
            "duplicates": -1,
            "bad_dim": bad_dim,
            "bad_range": bad_range,
            "conflicting_vertices": -1,
            "conflicting_pairs": -1,
            "pass": False,
        }
    uniq_list = list(dict.fromkeys(pts))
    dups = n - len(uniq_list)
    B = [[0] * q for _ in range(d)]
    for idx, p in enumerate(uniq_list):
        bit = 1 << idx
        for j, c in enumerate(p):
            B[j][c] |= bit
    all_bits = (1 << len(uniq_list)) - 1
    conflicting_verts = 0
    pair_double = 0
    for idx, p in enumerate(uniq_list):
        self_bit = 1 << idx
        m = all_bits
        for j, c in enumerate(p):
            Bj = B[j]
            m &= Bj[(c - 1) % q] | Bj[c] | Bj[(c + 1) % q]
            if m == self_bit:
                break
        m ^= self_bit
        if m:
            conflicting_verts += 1
            pair_double += m.bit_count()
    pairs = pair_double // 2
    return {
        "method": "bitmask_zq_d",
        "parsed": n,
        "unique": len(uniq_list),
        "duplicates": dups,
        "bad_dim": bad_dim,
        "bad_range": bad_range,
        "conflicting_vertices": conflicting_verts,
        "conflicting_pairs": pairs,
        "pass": (dups == 0 and bad_dim == 0 and bad_range == 0 and pairs == 0),
    }


def verify_cycle_method_b_lee(pts: list[tuple[int, ...]], q: int, d: int, chunk: int = 512) -> dict[str, Any]:
    """Method B: exact vectorized NumPy chunked all-pairs Lee distance over Z_q^d."""
    if not pts:
        return {
            "method": "numpy_all_pairs_lee",
            "parsed": 0,
            "unique": 0,
            "duplicates": 0,
            "bad_dim": 0,
            "bad_range": 0,
            "conflicting_pairs": 0,
            "pass": True,
        }
    bad_dim = sum(1 for p in pts if len(p) != d)
    if bad_dim > 0:
        return {
            "method": "numpy_all_pairs_lee",
            "parsed": len(pts),
            "unique": -1,
            "duplicates": -1,
            "bad_dim": bad_dim,
            "bad_range": -1,
            "conflicting_pairs": -1,
            "pass": False,
        }
    arr = np.asarray(pts, dtype=np.int64)
    bad_range = int(np.sum(np.any((arr < 0) | (arr >= q), axis=1)))
    if bad_range > 0:
        return {
            "method": "numpy_all_pairs_lee",
            "parsed": int(arr.shape[0]),
            "unique": -1,
            "duplicates": -1,
            "bad_dim": 0,
            "bad_range": bad_range,
            "conflicting_pairs": -1,
            "pass": False,
        }
    if q ** d < (1 << 62):
        pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
        ids = arr @ pows
        _, first_idx = np.unique(ids, return_index=True)
        uarr = arr[np.sort(first_idx)]
    else:
        _, first_idx = np.unique(arr, axis=0, return_index=True)
        uarr = arr[np.sort(first_idx)]
    dups = int(arr.shape[0] - uarr.shape[0])
    m = int(uarr.shape[0])
    conflicts = 0
    for i0 in range(0, m, chunk):
        i1 = min(m, i0 + chunk)
        block = uarr[i0:i1]
        other = uarr[i0:]
        close = np.ones((i1 - i0, other.shape[0]), dtype=bool)
        for ax in range(d):
            diff = np.abs(block[:, ax : ax + 1] - other[None, :, ax])
            lee = np.minimum(diff, q - diff)
            close &= lee <= 1
        loc_r = np.arange(i1 - i0)[:, None]
        loc_c = np.arange(other.shape[0])[None, :]
        close &= loc_c > loc_r
        if close.any():
            conflicts += int(close.sum())
    return {
        "method": "numpy_all_pairs_lee",
        "parsed": int(arr.shape[0]),
        "unique": m,
        "duplicates": dups,
        "bad_dim": 0,
        "bad_range": 0,
        "conflicting_pairs": conflicts,
        "pass": (dups == 0 and bad_range == 0 and conflicts == 0),
    }


def double_verify_cycle_entry(
    entry_id: str,
    worker: str,
    path: Path,
    file_sha: str,
    pts: list[tuple[int, ...]],
    q: int,
    d: int,
    graph_key: str | None = None,
    claimed_m: int | None = None,
) -> dict[str, Any]:
    res_a = verify_cycle_method_a_bitmask(pts, q, d)
    res_b = verify_cycle_method_b_lee(pts, q, d)
    agree = (
        res_a["unique"] == res_b["unique"]
        and res_a["duplicates"] == res_b["duplicates"]
        and res_a["conflicting_pairs"] == res_b["conflicting_pairs"]
        and res_a["pass"] == res_b["pass"]
    )
    M = res_a["unique"]
    m_match = (claimed_m is None) or (claimed_m == M)
    passed = bool(res_a["pass"] and res_b["pass"] and agree and m_match)
    gkey = graph_key or (f"C{q}_sq" if d == 2 else f"C{q}_d{d}")
    rate = (float(M) ** (1.0 / d)) if (M > 0 and d > 0) else None
    return {
        "id": entry_id,
        "worker": worker,
        "path": str(path.relative_to(REPO_ROOT)),
        "graph_key": gkey,
        "kind": "cycle_power_coords",
        "q": q,
        "d": d,
        "M": M,
        "claimed_M": claimed_m,
        "claimed_M_match": m_match,
        "rate": round(rate, 12) if rate is not None else None,
        "file_sha256": file_sha,
        "canon_sha256": sha256_coords(pts) if (res_a["pass"] and res_b["pass"] and agree) else None,
        "method_a": res_a,
        "method_b": res_b,
        "methods_agree": agree,
        "verified": True,
        "pass": passed,
    }


# ---------------------------------------------------------------------------
# Dual Exact Independent-Set Verifiers: General Graphs (V, E)
# ---------------------------------------------------------------------------

def verify_graph_method_a_bitmask(adj: np.ndarray, subset: list[int]) -> dict[str, Any]:
    """Method A: exact Python big-int adjacency bitmasks."""
    n = int(adj.shape[0])
    bad_range = sum(1 for v in subset if not isinstance(v, int) or isinstance(v, bool) or v < 0 or v >= n)
    if bad_range > 0:
        return {
            "method": "bitmask_adj",
            "n_vertices": n,
            "parsed": len(subset),
            "unique": -1,
            "duplicates": -1,
            "bad_range": bad_range,
            "conflicting_pairs": -1,
            "pass": False,
        }
    uniq = list(dict.fromkeys(subset))
    dups = len(subset) - len(uniq)
    adj_mask = [0] * n
    for u in range(n):
        m = 0
        row = adj[u].tolist()
        for v, val in enumerate(row):
            if val and u != v:
                m |= 1 << v
        adj_mask[u] = m
    sub_mask = 0
    for v in uniq:
        sub_mask |= 1 << v
    pair_double = 0
    conflicting_verts = 0
    for v in uniq:
        hits = adj_mask[v] & sub_mask
        if hits:
            conflicting_verts += 1
            pair_double += hits.bit_count()
    pairs = pair_double // 2
    return {
        "method": "bitmask_adj",
        "n_vertices": n,
        "parsed": len(subset),
        "unique": len(uniq),
        "duplicates": dups,
        "bad_range": 0,
        "conflicting_vertices": conflicting_verts,
        "conflicting_pairs": pairs,
        "pass": (dups == 0 and pairs == 0),
    }


def verify_graph_method_b_numpy(adj: np.ndarray, subset: list[int]) -> dict[str, Any]:
    """Method B: exact NumPy adjacency submatrix + symmetry/loopless check."""
    n = int(adj.shape[0])
    sym_ok = bool(adj.ndim == 2 and adj.shape[0] == adj.shape[1] and np.array_equal(adj, adj.T))
    diag_zero = bool(np.all(np.diag(adj) == 0))
    bad_range = sum(1 for v in subset if not isinstance(v, int) or isinstance(v, bool) or v < 0 or v >= n)
    if bad_range > 0 or not sym_ok or not diag_zero:
        return {
            "method": "numpy_adj_submatrix",
            "n_vertices": n,
            "sym_ok": sym_ok,
            "diag_zero": diag_zero,
            "parsed": len(subset),
            "unique": -1,
            "duplicates": -1,
            "bad_range": bad_range,
            "conflicting_pairs": -1,
            "pass": False,
        }
    arr = np.asarray(subset, dtype=np.int64)
    uniq = np.unique(arr)
    dups = int(arr.shape[0] - uniq.shape[0])
    if uniq.shape[0] == 0:
        conflicts = 0
    else:
        sub = adj[np.ix_(uniq, uniq)]
        conflicts = int(np.count_nonzero(np.triu(sub, k=1)))
    return {
        "method": "numpy_adj_submatrix",
        "n_vertices": n,
        "sym_ok": sym_ok,
        "diag_zero": diag_zero,
        "parsed": int(arr.shape[0]),
        "unique": int(uniq.shape[0]),
        "duplicates": dups,
        "bad_range": 0,
        "conflicting_pairs": conflicts,
        "pass": (sym_ok and diag_zero and dups == 0 and conflicts == 0),
    }


def double_verify_graph_entry(
    entry_id: str,
    worker: str,
    path: Path,
    file_sha: str,
    gkey: str,
    adj: np.ndarray,
    subset: list[int],
    claimed_m: int | None = None,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    res_a = verify_graph_method_a_bitmask(adj, subset)
    res_b = verify_graph_method_b_numpy(adj, subset)
    agree = (
        res_a["unique"] == res_b["unique"]
        and res_a["duplicates"] == res_b["duplicates"]
        and res_a["conflicting_pairs"] == res_b["conflicting_pairs"]
        and res_a["pass"] == res_b["pass"]
    )
    M = res_a["unique"]
    m_match = (claimed_m is None) or (claimed_m == M)
    passed = bool(res_a["pass"] and res_b["pass"] and agree and m_match)
    out: dict[str, Any] = {
        "id": entry_id,
        "worker": worker,
        "path": str(path.relative_to(REPO_ROOT)),
        "graph_key": gkey,
        "kind": "general_graph_subset",
        "n_vertices": int(adj.shape[0]),
        "n_edges": int(np.count_nonzero(np.triu(adj, k=1))),
        "M": M,
        "claimed_M": claimed_m,
        "claimed_M_match": m_match,
        "file_sha256": file_sha,
        "canon_sha256": sha256_vertex_subset(subset) if (res_a["pass"] and res_b["pass"] and agree) else None,
        "method_a": res_a,
        "method_b": res_b,
        "methods_agree": agree,
        "verified": True,
        "pass": passed,
    }
    if extra:
        out.update(extra)
    return out


def verify_cohomomorphism(A_G: np.ndarray, A_H: np.ndarray, mapping: list[int]) -> dict[str, Any]:
    """Verify f: V(G) -> V(H) is a co-homomorphism G <= H (i.e. hom Gbar -> Hbar)."""
    ng, nh = int(A_G.shape[0]), int(A_H.shape[0])
    if len(mapping) != ng:
        return {"pass": False, "error": f"len(mapping)={len(mapping)} != |V(G)|={ng}"}
    if any(not isinstance(x, int) or isinstance(x, bool) or x < 0 or x >= nh for x in mapping):
        return {"pass": False, "error": "mapping target out of range"}
    violations = 0
    for u in range(ng):
        for v in range(u + 1, ng):
            if A_G[u, v] == 0:
                fu, fv = mapping[u], mapping[v]
                if fu == fv or A_H[fu, fv] != 0:
                    violations += 1
    return {"pass": violations == 0, "violations": violations, "n_G": ng, "n_H": nh}


def parse_edges_to_adj(edges: list[Any], n_vertices: int | None = None) -> np.ndarray | None:
    if not isinstance(edges, list):
        return None
    pairs: list[tuple[int, int]] = []
    max_v = -1
    for e in edges:
        if isinstance(e, (list, tuple)) and len(e) == 2 and all(isinstance(x, int) and not isinstance(x, bool) for x in e):
            u, v = int(e[0]), int(e[1])
            pairs.append((u, v))
            max_v = max(max_v, u, v)
        else:
            return None
    n = n_vertices if (isinstance(n_vertices, int) and n_vertices > max_v) else (max_v + 1)
    if n <= 0 or n > 5000:
        return None
    A = np.zeros((n, n), dtype=np.uint8)
    for u, v in pairs:
        if 0 <= u < n and 0 <= v < n and u != v:
            A[u, v] = 1
            A[v, u] = 1
    return A


def parse_adj_matrix(mat: Any) -> np.ndarray | None:
    if not isinstance(mat, list) or not mat or len(mat) > 5000:
        return None
    n = len(mat)
    if not all(
        isinstance(r, list) and len(r) == n and all(isinstance(x, int) and not isinstance(x, bool) and x in (0, 1) for x in r)
        for r in mat
    ):
        return None
    return np.asarray(mat, dtype=np.uint8)


def is_coord_list(val: Any) -> bool:
    return (
        isinstance(val, list)
        and len(val) > 0
        and all(isinstance(r, list) and len(r) >= 1 and all(isinstance(x, int) and not isinstance(x, bool) for x in r) for r in val)
    )


def is_int_list(val: Any) -> bool:
    return isinstance(val, list) and len(val) > 0 and all(isinstance(x, int) and not isinstance(x, bool) for x in val)


# ---------------------------------------------------------------------------
# Self-Test Suite (Positive + Adversarial Mutations)
# ---------------------------------------------------------------------------

def run_self_tests() -> dict[str, Any]:
    cases: list[dict[str, Any]] = []

    c5_opt = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    a1 = verify_cycle_method_a_bitmask(c5_opt, 5, 2)
    b1 = verify_cycle_method_b_lee(c5_opt, 5, 2)
    cases.append({"case": "pos_C5_sq_M5", "ok": a1["pass"] and b1["pass"] and a1["conflicting_pairs"] == b1["conflicting_pairs"] == 0})

    c5_bad = [(0, 0), (1, 1), (2, 4), (3, 1), (4, 3)]
    a2 = verify_cycle_method_a_bitmask(c5_bad, 5, 2)
    b2 = verify_cycle_method_b_lee(c5_bad, 5, 2)
    cases.append({"case": "neg_C5_sq_conflict", "a_pairs": a2["conflicting_pairs"], "b_pairs": b2["conflicting_pairs"], "ok": (not a2["pass"]) and (not b2["pass"]) and a2["conflicting_pairs"] == b2["conflicting_pairs"] == 1})

    c5_dup = [(0, 0), (0, 0), (1, 2), (2, 4), (3, 1)]
    a3 = verify_cycle_method_a_bitmask(c5_dup, 5, 2)
    b3 = verify_cycle_method_b_lee(c5_dup, 5, 2)
    cases.append({"case": "neg_C5_sq_duplicate", "a_dups": a3["duplicates"], "b_dups": b3["duplicates"], "ok": (not a3["pass"]) and (not b3["pass"]) and a3["duplicates"] == b3["duplicates"] == 1})

    c7_oor = [(0, 0), (7, 2)]
    a4 = verify_cycle_method_a_bitmask(c7_oor, 7, 2)
    b4 = verify_cycle_method_b_lee(c7_oor, 7, 2)
    cases.append({"case": "neg_C7_sq_out_of_range", "a_oor": a4["bad_range"], "b_oor": b4["bad_range"], "ok": (not a4["pass"]) and (not b4["pass"]) and a4["unique"] == b4["unique"] == -1 and a4["bad_range"] == b4["bad_range"] == 1})

    _, cbar9_A = build_canonical_graph("Cbar_9")  # type: ignore[misc]
    a5 = verify_graph_method_a_bitmask(cbar9_A, [0, 1])
    b5 = verify_graph_method_b_numpy(cbar9_A, [0, 1])
    cases.append({"case": "pos_Cbar9_ind2", "ok": a5["pass"] and b5["pass"]})

    a6 = verify_graph_method_a_bitmask(cbar9_A, [0, 2])
    b6 = verify_graph_method_b_numpy(cbar9_A, [0, 2])
    cases.append({"case": "neg_Cbar9_edge", "a_pairs": a6["conflicting_pairs"], "b_pairs": b6["conflicting_pairs"], "ok": (not a6["pass"]) and (not b6["pass"]) and a6["conflicting_pairs"] == b6["conflicting_pairs"] == 1})

    _, p6_A = build_canonical_graph("P_6")  # type: ignore[misc]
    _, kbar3_A = build_canonical_graph("Kbar_3")  # type: ignore[misc]
    ch_ok = verify_cohomomorphism(p6_A, kbar3_A, [0, 0, 1, 1, 2, 2])
    ch_bad = verify_cohomomorphism(p6_A, kbar3_A, [0, 0, 0, 1, 2, 2])
    cases.append({"case": "cohom_P6_le_Kbar3", "ok": ch_ok["pass"] and (not ch_bad["pass"])})

    return {
        "total": len(cases),
        "passed": sum(1 for c in cases if c["ok"]),
        "all_pass": all(c["ok"] for c in cases),
        "cases": cases,
    }


# ---------------------------------------------------------------------------
# Specialized Handlers for Known Pod 4 Witness Schemas
# ---------------------------------------------------------------------------

def infer_qd_from_txt(path: Path, header_lines: list[str], row_len: int) -> tuple[int | None, int | None]:
    text = path.name + " " + " ".join(header_lines[:10])
    q: int | None = None
    d: int | None = row_len
    m_q = re.search(r"(?:^|[^a-zA-Z0-9])q\s*=\s*(\d+)", text)
    if m_q:
        q = int(m_q.group(1))
    if q is None:
        m_c = re.search(r"(?:^|[^a-zA-Z0-9])[cC]_?(\d+)(?:sq|_sq|\^|_|x|d|$|[^0-9])", path.name)
        if m_c and int(m_c.group(1)) in (5, 7, 9, 11, 13, 15, 17, 19, 21, 23):
            q = int(m_c.group(1))
    if q is None and (re.search(r"d[4-8]_", path.name) or "st70_k5_w5" in path.name or row_len >= 4):
        q = 7
    return q, d


def decode_base7_id(val: int, d: int) -> tuple[int, ...]:
    coords = [0] * d
    tmp = val
    for j in range(d - 1, -1, -1):
        coords[j] = tmp % 7
        tmp //= 7
    return tuple(coords)


def verify_txt_file(path: Path, worker: str) -> tuple[dict[str, Any] | None, dict[str, Any] | None]:
    raw = path.read_bytes()
    file_sha = sha256_bytes(raw)
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        return None, {"path": str(path.relative_to(REPO_ROOT)), "reason": "non-UTF8 text"}
    header_lines: list[str] = []
    rows: list[tuple[int, ...]] = []
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            header_lines.append(s)
            continue
        toks = s.split()
        if not all(re.fullmatch(r"-?\d+", t) for t in toks):
            return None, {"path": str(path.relative_to(REPO_ROOT)), "reason": "non-integer text file"}
        rows.append(tuple(int(t) for t in toks))
    if not rows:
        return None, {"path": str(path.relative_to(REPO_ROOT)), "reason": "empty text file"}
    row_lens = {len(r) for r in rows}
    if len(row_lens) != 1:
        return {
            "id": f"{worker}:{path.relative_to(POD_DIR / worker)}",
            "worker": worker,
            "path": str(path.relative_to(REPO_ROOT)),
            "file_sha256": file_sha,
            "kind": "ragged_int_rows",
            "verified": False,
            "pass": False,
            "reason": f"ragged row lengths {sorted(row_lens)}",
        }, None
    row_len = next(iter(row_lens))
    # Special case: 1-column big-endian base-7 ID file (e.g. witness_p4_w09_d7_3674_ids.txt)
    if row_len == 1 and "ids" in path.name.lower():
        m_d = re.search(r"d(\d+)", path.name.lower())
        d = int(m_d.group(1)) if m_d else 7
        ids = [r[0] for r in rows]
        bad = sum(1 for v in ids if v < 0 or v >= 7 ** d)
        if bad > 0:
            return {
                "id": f"{worker}:{path.relative_to(POD_DIR / worker)}",
                "worker": worker,
                "path": str(path.relative_to(REPO_ROOT)),
                "file_sha256": file_sha,
                "kind": "base7_id_file",
                "d": d,
                "bad_range": bad,
                "verified": True,
                "pass": False,
            }, None
        pts = [decode_base7_id(v, d) for v in ids]
        ent = double_verify_cycle_entry(
            f"{worker}:{path.relative_to(POD_DIR / worker)}",
            worker,
            path,
            file_sha,
            pts,
            7,
            d,
            graph_key=f"C7_d{d}",
        )
        ent["kind"] = "cycle_power_base7_ids"
        return ent, None

    q, d = infer_qd_from_txt(path, header_lines, row_len)
    if q is None or d is None:
        return None, {"path": str(path.relative_to(REPO_ROOT)), "reason": "could not infer (q, d)"}
    return double_verify_cycle_entry(
        f"{worker}:{path.relative_to(POD_DIR / worker)}",
        worker,
        path,
        file_sha,
        rows,
        q,
        d,
    ), None


def verify_standalone_witness_json(path: Path, worker: str) -> tuple[list[dict[str, Any]], dict[str, Any] | None]:
    raw = path.read_bytes()
    file_sha = sha256_bytes(raw)
    try:
        obj = json.loads(raw.decode("utf-8"))
    except Exception as exc:  # noqa: BLE001
        return [], {"path": str(path.relative_to(REPO_ROOT)), "reason": f"json error: {exc}"}
    if not isinstance(obj, dict):
        return [], {"path": str(path.relative_to(REPO_ROOT)), "reason": "top-level JSON not object"}
    if "vertices" in obj and is_coord_list(obj["vertices"]):
        pts = [tuple(int(x) for x in r) for r in obj["vertices"]]
        row_len = len(pts[0]) if len({len(r) for r in pts}) == 1 else None
        if row_len is None:
            return [], {"path": str(path.relative_to(REPO_ROOT)), "reason": "ragged vertices"}
        q = obj.get("n") if isinstance(obj.get("n"), int) else None
        d = obj.get("d") if isinstance(obj.get("d"), int) else row_len
        if q is None:
            g_str = str(obj.get("graph", path.name))
            m_c = re.search(r"[cC]_?(\d+)", g_str)
            q = int(m_c.group(1)) if m_c else (7 if d >= 4 else None)
        if q is None:
            return [], {"path": str(path.relative_to(REPO_ROOT)), "reason": "cannot infer q"}
        gkey = normalize_graph_name(str(obj["graph"])) if isinstance(obj.get("graph"), str) else (f"C{q}_sq" if d == 2 else f"C{q}_d{d}")
        claimed_m = obj.get("size", obj.get("M", obj.get("alpha")))
        ent = double_verify_cycle_entry(
            f"{worker}:{path.relative_to(POD_DIR / worker)}#vertices",
            worker,
            path,
            file_sha,
            pts,
            q,
            d,
            graph_key=gkey,
            claimed_m=claimed_m if isinstance(claimed_m, int) else None,
        )
        return [ent], None
    return [], {"path": str(path.relative_to(REPO_ROOT)), "reason": "unrecognized standalone witness JSON schema"}


def verify_worker_output_json(path: Path, worker: str) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Schema-aware verifier for rich output.json files (w19, w20, w21, w22, w26, etc.)."""
    raw = path.read_bytes()
    file_sha = sha256_bytes(raw)
    try:
        obj = json.loads(raw.decode("utf-8"))
    except Exception as exc:  # noqa: BLE001
        return [], [{"path": str(path.relative_to(REPO_ROOT)), "reason": f"json error: {exc}"}]
    if not isinstance(obj, dict):
        return [], []

    entries: list[dict[str, Any]] = []
    notes: list[dict[str, Any]] = []

    # --- Schema 1: r2_p4_w19 graph suite + co-homomorphisms ---
    if "graphs" in obj and isinstance(obj["graphs"], dict) and "cohomomorphisms_verified" in obj:
        adj_map: dict[str, np.ndarray] = {}
        for gname, gdata in obj["graphs"].items():
            if not isinstance(gdata, dict):
                continue
            gkey = normalize_graph_name(gname)
            adj = parse_adj_matrix(gdata.get("adjacency_matrix"))
            if adj is None and isinstance(gdata.get("edges"), list):
                nv = gdata.get("stats", {}).get("n") if isinstance(gdata.get("stats"), dict) else None
                adj = parse_edges_to_adj(gdata["edges"], nv)
            if adj is None:
                continue
            adj_map[gkey] = adj
            canon = build_canonical_graph(gkey)
            canon_match = bool(canon is not None and np.array_equal(canon[1], adj))
            ind = gdata.get("independence")
            if isinstance(ind, dict):
                # Look for explicit witness vertex subset
                subset = None
                for sk in ("max_independent_set", "witness", "canonical_witness", "sample_max_set", "example", "indices", "set"):
                    if sk in ind and is_int_list(ind[sk]):
                        subset = [int(x) for x in ind[sk]]
                        break
                if subset is None and "all_max_independent_sets" in ind and isinstance(ind["all_max_independent_sets"], list) and ind["all_max_independent_sets"]:
                    first = ind["all_max_independent_sets"][0]
                    if is_int_list(first):
                        subset = [int(x) for x in first]
                claimed_alpha = ind.get("alpha") if isinstance(ind.get("alpha"), int) else None
                if subset is not None:
                    ent = double_verify_graph_entry(
                        f"{worker}:output.json#graphs.{gkey}.ind",
                        worker,
                        path,
                        file_sha,
                        gkey,
                        adj,
                        subset,
                        claimed_m=claimed_alpha,
                        extra={"canonical_adj_exact_match": canon_match},
                    )
                    entries.append(ent)
                else:
                    # Still verify adjacency matrix matches canonical graph and brute-force alpha for n <= 17
                    alpha_exact = None
                    if int(adj.shape[0]) <= 17:
                        # Exact brute-force independence number via bitmask DFS on small graphs
                        n_v = int(adj.shape[0])
                        adj_m = [0] * n_v
                        for u in range(n_v):
                            for v in range(n_v):
                                if u != v and adj[u, v]:
                                    adj_m[u] |= 1 << v
                        best_set: list[int] = []
                        def dfs(start_mask: int, chosen: list[int]) -> None:
                            nonlocal best_set
                            if len(chosen) + start_mask.bit_count() <= len(best_set):
                                return
                            if start_mask == 0:
                                if len(chosen) > len(best_set):
                                    best_set = chosen.copy()
                                return
                            lsb = start_mask & -start_mask
                            u = lsb.bit_length() - 1
                            rem = start_mask ^ lsb
                            dfs(rem & ~adj_m[u], chosen + [u])
                            dfs(rem, chosen)
                        dfs((1 << n_v) - 1, [])
                        alpha_exact = len(best_set)
                        ent = double_verify_graph_entry(
                            f"{worker}:output.json#graphs.{gkey}.recomputed_max_ind",
                            worker,
                            path,
                            file_sha,
                            gkey,
                            adj,
                            best_set,
                            claimed_m=claimed_alpha,
                            extra={
                                "canonical_adj_exact_match": canon_match,
                                "alpha_source": "independently_recomputed_from_adj",
                                "recomputed_alpha": alpha_exact,
                            },
                        )
                        entries.append(ent)
        for ck, cdata in obj["cohomomorphisms_verified"].items():
            if not isinstance(cdata, dict) or not is_int_list(cdata.get("map")):
                continue
            fg = normalize_graph_name(str(cdata.get("from", "")))
            tg = normalize_graph_name(str(cdata.get("to", "")))
            A_G = adj_map.get(fg)
            A_H = adj_map.get(tg)
            if A_G is None:
                bg = build_canonical_graph(fg)
                A_G = bg[1] if bg else None
            if A_H is None:
                bh = build_canonical_graph(tg)
                A_H = bh[1] if bh else None
            if A_G is not None and A_H is not None:
                ch = verify_cohomomorphism(A_G, A_H, [int(x) for x in cdata["map"]])
                entries.append({
                    "id": f"{worker}:output.json#cohom.{fg}_le_{tg}",
                    "worker": worker,
                    "path": str(path.relative_to(REPO_ROOT)),
                    "graph_key": f"{fg}<={tg}",
                    "kind": "cohomomorphism",
                    "file_sha256": file_sha,
                    "cohom_result": ch,
                    "verified": True,
                    "pass": bool(ch["pass"]),
                })
        return entries, notes

    # --- Schema 2: r2_p4_w20 Cbar_7 sqcup K_1 ---
    if isinstance(obj.get("graph"), dict) and "edges" in obj["graph"] and "n_vertices" in obj["graph"]:
        gd = obj["graph"]
        gkey = normalize_graph_name(str(gd.get("name", worker)))
        adj = parse_edges_to_adj(gd["edges"], gd["n_vertices"])
        if adj is not None:
            canon = build_canonical_graph(gkey)
            canon_match = bool(canon is not None and np.array_equal(canon[1], adj))
            # Check max independent set directly on G
            n_v = int(adj.shape[0])
            adj_m = [0] * n_v
            for u in range(n_v):
                for v in range(n_v):
                    if u != v and adj[u, v]:
                        adj_m[u] |= 1 << v
            best_set = []
            def dfs2(mask: int, chosen: list[int]) -> None:
                nonlocal best_set
                if len(chosen) + mask.bit_count() <= len(best_set):
                    return
                if mask == 0:
                    if len(chosen) > len(best_set):
                        best_set = chosen.copy()
                    return
                lsb = mask & -mask
                u = lsb.bit_length() - 1
                rem = mask ^ lsb
                dfs2(rem & ~adj_m[u], chosen + [u])
                dfs2(rem, chosen)
            dfs2((1 << n_v) - 1, [])
            ind_stats = gd.get("independence_stats_Cbar7_sqcup_K1", {})
            claimed_a = ind_stats.get("alpha") if isinstance(ind_stats, dict) and isinstance(ind_stats.get("alpha"), int) else None
            entries.append(double_verify_graph_entry(
                f"{worker}:output.json#graph.{gkey}.recomputed_max_ind",
                worker,
                path,
                file_sha,
                gkey,
                adj,
                best_set,
                claimed_m=claimed_a,
                extra={"canonical_adj_exact_match": canon_match},
            ))
            # Strong product C_7 x G witnesses (flat indices 0..55)
            c7_A = build_cycle_adj(7)
            prod_A = strong_product_adj(c7_A, adj)
            if is_int_list(gd.get("strong_product_C7_x_G_alpha_witness")):
                wit = [int(x) for x in gd["strong_product_C7_x_G_alpha_witness"]]
                ca = gd.get("strong_product_C7_x_G_alpha")
                entries.append(double_verify_graph_entry(
                    f"{worker}:output.json#C7_x_{gkey}.alpha_witness",
                    worker,
                    path,
                    file_sha,
                    f"C7_x_{gkey}",
                    prod_A,
                    wit,
                    claimed_m=ca if isinstance(ca, int) else None,
                ))
            if is_int_list(gd.get("diagonal_flat_indices_in_C7_x_G")):
                diag_w = [int(x) for x in gd["diagonal_flat_indices_in_C7_x_G"]]
                entries.append(double_verify_graph_entry(
                    f"{worker}:output.json#C7_x_{gkey}.diagonal_Delta",
                    worker,
                    path,
                    file_sha,
                    f"C7_x_{gkey}_Delta",
                    prod_A,
                    diag_w,
                    claimed_m=7,
                ))
            # Co-homomorphisms in w20
            if isinstance(obj.get("cohomomorphisms"), dict):
                for ck, cd in obj["cohomomorphisms"].items():
                    if not isinstance(cd, dict) or not is_int_list(cd.get("map")):
                        continue
                    m_ch = re.fullmatch(r"(.+)_le_(.+)", ck)
                    if not m_ch:
                        continue
                    lhs = gkey if m_ch.group(1) == "G" else normalize_graph_name(m_ch.group(1))
                    rhs = gkey if m_ch.group(2) == "G" else normalize_graph_name(m_ch.group(2))
                    AL = adj if lhs == gkey else (build_canonical_graph(lhs)[1] if build_canonical_graph(lhs) else None)
                    AR = adj if rhs == gkey else (build_canonical_graph(rhs)[1] if build_canonical_graph(rhs) else None)
                    if AL is not None and AR is not None:
                        ch = verify_cohomomorphism(AL, AR, [int(x) for x in cd["map"]])
                        entries.append({
                            "id": f"{worker}:output.json#cohom.{lhs}_le_{rhs}",
                            "worker": worker,
                            "path": str(path.relative_to(REPO_ROOT)),
                            "graph_key": f"{lhs}<={rhs}",
                            "kind": "cohomomorphism",
                            "file_sha256": file_sha,
                            "cohom_result": ch,
                            "verified": True,
                            "pass": bool(ch["pass"]),
                        })
        return entries, notes

    # --- Schema 3: r2_p4_w22 G_27 (Schlafli SRG(27,10,1,5)) ---
    if isinstance(obj.get("graph"), dict) and "adjacency_G27" in obj["graph"]:
        adj = parse_adj_matrix(obj["graph"]["adjacency_G27"])
        if adj is not None:
            srg = verify_srg_params(adj)
            sixers = obj.get("independence_and_clique_numbers", {}).get("all_72_sixers_indices", [])
            claimed_alpha = obj.get("independence_and_clique_numbers", {}).get("alpha_G27_exact")
            all_pass = True
            all_agree = True
            bad_sixers = 0
            canon_shas: set[str] = set()
            for s in sixers:
                if not is_int_list(s):
                    bad_sixers += 1
                    all_pass = False
                    continue
                sv = [int(x) for x in s]
                ra = verify_graph_method_a_bitmask(adj, sv)
                rb = verify_graph_method_b_numpy(adj, sv)
                agree = ra["unique"] == rb["unique"] and ra["conflicting_pairs"] == rb["conflicting_pairs"] and ra["pass"] == rb["pass"]
                if not agree:
                    all_agree = False
                if not (ra["pass"] and rb["pass"] and agree and ra["unique"] == 6):
                    bad_sixers += 1
                    all_pass = False
                else:
                    canon_shas.add(sha256_vertex_subset(sv))
            # Verify no independent set of size 7 exists in G_27? (fast exact branch-and-bound on 27 vertices with deg 10)
            # First record the verified canonical 6-set + summary of all 72 sixers.
            first_sixer = [int(x) for x in sixers[0]] if sixers else []
            ent = double_verify_graph_entry(
                f"{worker}:output.json#G27.all_72_sixers",
                worker,
                path,
                file_sha,
                "G27",
                adj,
                first_sixer,
                claimed_m=claimed_alpha if isinstance(claimed_alpha, int) else 6,
                extra={
                    "srg_verified": srg,
                    "sixers_checked": len(sixers),
                    "sixers_unique_canonical": len(canon_shas),
                    "sixers_failed": bad_sixers,
                    "all_sixers_methods_agree": all_agree,
                },
            )
            ent["methods_agree"] = bool(ent["methods_agree"] and all_agree)
            ent["pass"] = bool(ent["pass"] and all_pass and srg.get("parameters") == [27, 10, 1, 5] and len(canon_shas) == 72)
            entries.append(ent)
        return entries, notes

    # --- Schema 4: r2_p4_w21 Paley(17) top-level adjacency_matrix ---
    if "adjacency_matrix" in obj and "independence_and_clique" in obj:
        adj = parse_adj_matrix(obj["adjacency_matrix"])
        if adj is not None:
            gkey = normalize_graph_name(str(obj.get("object", worker)))
            canon = build_canonical_graph(gkey)
            canon_match = bool(canon is not None and np.array_equal(canon[1], adj))
            srg = verify_srg_params(adj)
            ic = obj.get("independence_and_clique", {})
            wit = ic.get("example_ind3")
            claimed_a = ic.get("alpha")
            if is_int_list(wit):
                entries.append(double_verify_graph_entry(
                    f"{worker}:output.json#{gkey}.example_ind3",
                    worker,
                    path,
                    file_sha,
                    gkey,
                    adj,
                    [int(x) for x in wit],
                    claimed_m=claimed_a if isinstance(claimed_a, int) else None,
                    extra={
                        "canonical_adj_exact_match": canon_match,
                        "srg_verified": srg,
                    },
                ))
            ch_root = obj.get("cohomomorphisms", {})
            g_le_p = ch_root.get("G_le_Paley17") if isinstance(ch_root, dict) else None
            if isinstance(g_le_p, dict):
                for sg, cd in g_le_p.items():
                    if not isinstance(cd, dict) or not cd.get("exists") or not is_int_list(cd.get("map")):
                        continue
                    bg = build_canonical_graph(sg)
                    if bg is not None:
                        ch = verify_cohomomorphism(bg[1], adj, [int(x) for x in cd["map"]])
                        entries.append({
                            "id": f"{worker}:output.json#cohom.{bg[0]}_le_{gkey}",
                            "worker": worker,
                            "path": str(path.relative_to(REPO_ROOT)),
                            "graph_key": f"{bg[0]}<={gkey}",
                            "kind": "cohomomorphism",
                            "file_sha256": file_sha,
                            "cohom_result": ch,
                            "verified": True,
                            "pass": bool(ch["pass"]),
                        })
            return entries, notes

    # --- Schema 5: generic graph output.json ---
    if isinstance(obj.get("graph"), dict):
        gd = obj["graph"]
        adj = parse_adj_matrix(gd.get("adjacency_matrix", gd.get("adj_matrix")))
        if adj is None and "edges" in gd:
            nv = gd.get("n_vertices", gd.get("n"))
            adj = parse_edges_to_adj(gd["edges"], nv if isinstance(nv, int) else None)
        gkey = normalize_graph_name(str(gd.get("name", worker)))
        if adj is not None:
            ind_list = gd.get("max_independent_set", obj.get("max_independent_set", obj.get("witness")))
            if is_int_list(ind_list):
                entries.append(double_verify_graph_entry(
                    f"{worker}:output.json#{gkey}.witness",
                    worker,
                    path,
                    file_sha,
                    gkey,
                    adj,
                    [int(x) for x in ind_list],
                ))
            elif int(adj.shape[0]) <= 17:
                n_v = int(adj.shape[0])
                adj_m = [0] * n_v
                for u in range(n_v):
                    for v in range(n_v):
                        if u != v and adj[u, v]:
                            adj_m[u] |= 1 << v
                best_set = []
                def dfs3(mask: int, chosen: list[int]) -> None:
                    nonlocal best_set
                    if len(chosen) + mask.bit_count() <= len(best_set):
                        return
                    if mask == 0:
                        if len(chosen) > len(best_set):
                            best_set = chosen.copy()
                        return
                    lsb = mask & -mask
                    u = lsb.bit_length() - 1
                    rem = mask ^ lsb
                    dfs3(rem & ~adj_m[u], chosen + [u])
                    dfs3(rem, chosen)
                dfs3((1 << n_v) - 1, [])
                entries.append(double_verify_graph_entry(
                    f"{worker}:output.json#{gkey}.recomputed_max_ind",
                    worker,
                    path,
                    file_sha,
                    gkey,
                    adj,
                    best_set,
                ))
            return entries, notes

    notes.append({"path": str(path.relative_to(REPO_ROOT)), "reason": "stats/summary output.json (no standalone witness array)"})
    return entries, notes


def scan_worker(worker: str) -> dict[str, Any]:
    wdir = POD_DIR / worker
    if not wdir.exists():
        return {
            "worker": worker,
            "dir_exists": False,
            "state": "missing",
            "submission_present": False,
            "output_present": False,
            "manifest_present": False,
            "gate_result_present": False,
            "witness_entries": [],
            "skipped_files": [],
        }

    all_files = sorted(p for p in wdir.rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    if not all_files:
        return {
            "worker": worker,
            "dir_exists": True,
            "state": "present_empty",
            "file_count": 0,
            "submission_present": False,
            "output_present": False,
            "manifest_present": False,
            "gate_result_present": False,
            "witness_entries": [],
            "skipped_files": [],
        }

    sub_path = wdir / "submission.json"
    out_path = wdir / "output.json"
    man_path = wdir / "manifest.json"
    gate_path = wdir / "gate_result.json"

    sub_summary = None
    if sub_path.is_file():
        try:
            so = json.loads(sub_path.read_text(encoding="utf-8"))
            sub_summary = {
                "subteam": so.get("subteam"),
                "status": so.get("status"),
                "claim": so.get("claim"),
                "is_candidate": so.get("is_candidate"),
                "gate_passed": so.get("gate_passed"),
                "outputs": so.get("outputs"),
                "files": so.get("files"),
            }
        except Exception as exc:  # noqa: BLE001
            sub_summary = {"error": str(exc)}

    gate_summary = None
    if gate_path.is_file():
        try:
            go = json.loads(gate_path.read_text(encoding="utf-8"))
            gate_summary = {
                "gate_version": go.get("gate_version"),
                "passed": go.get("passed"),
                "failed_checks": go.get("failed_checks"),
            }
        except Exception as exc:  # noqa: BLE001
            gate_summary = {"error": str(exc)}

    witness_entries: list[dict[str, Any]] = []
    skipped_files: list[dict[str, Any]] = []
    cross_checks: list[dict[str, Any]] = []

    for fpath in all_files:
        name = fpath.name
        if name in SKIP_FILENAMES:
            continue
        if fpath.suffix.lower() in SKIP_SUFFIXES:
            continue
        if fpath.suffix.lower() == ".txt":
            ent, sk = verify_txt_file(fpath, worker)
            if ent is not None:
                witness_entries.append(ent)
            if sk is not None:
                skipped_files.append(sk)
        elif fpath.suffix.lower() == ".json" and name == "output.json":
            ents, sks = verify_worker_output_json(fpath, worker)
            witness_entries.extend(ents)
            skipped_files.extend(sks)
        elif fpath.suffix.lower() == ".json":
            ents, sk = verify_standalone_witness_json(fpath, worker)
            witness_entries.extend(ents)
            if sk is not None:
                skipped_files.append(sk)
        else:
            skipped_files.append({"path": str(fpath.relative_to(REPO_ROOT)), "reason": f"unhandled suffix {fpath.suffix}"})

    # Worker-specific exact cross-check: r2_p4_w23 coords vs base-7 IDs canonical SHA match
    coords_ents = [e for e in witness_entries if e.get("kind") == "cycle_power_coords" and "3674" in e["id"]]
    id_ents = [e for e in witness_entries if e.get("kind") == "cycle_power_base7_ids" and "3674" in e["id"]]
    if coords_ents and id_ents:
        eq = (coords_ents[0].get("canon_sha256") is not None) and (
            coords_ents[0].get("canon_sha256") == id_ents[0].get("canon_sha256")
        )
        cross_checks.append({
            "check": "coords_txt_equals_decoded_base7_ids_txt",
            "coords_sha256": coords_ents[0].get("canon_sha256"),
            "ids_sha256": id_ents[0].get("canon_sha256"),
            "pass": eq,
        })

    return {
        "worker": worker,
        "dir_exists": True,
        "state": "present_with_artifacts",
        "file_count": len(all_files),
        "submission_present": sub_path.is_file(),
        "output_present": out_path.is_file(),
        "manifest_present": man_path.is_file(),
        "gate_result_present": gate_path.is_file(),
        "submission_summary": sub_summary,
        "gate_summary": gate_summary,
        "cross_checks": cross_checks,
        "witness_entries": witness_entries,
        "skipped_files": skipped_files,
    }


def main() -> int:
    t0 = time.monotonic()
    self_tests = run_self_tests()

    worker_reports = [scan_worker(w) for w in TARGET_WORKERS]
    all_entries: list[dict[str, Any]] = []
    all_cross_checks: list[dict[str, Any]] = []
    for wr in worker_reports:
        all_entries.extend(wr["witness_entries"])
        all_cross_checks.extend(wr.get("cross_checks", []))

    verified_entries = [e for e in all_entries if e.get("verified")]
    passed_entries = [e for e in verified_entries if e.get("pass")]
    failed_entries = [e for e in all_entries if not e.get("pass")]
    disagreed_entries = [
        e for e in verified_entries
        if e.get("kind") in ("cycle_power_coords", "cycle_power_base7_ids", "general_graph_subset")
        and not e.get("methods_agree")
    ]
    cohom_entries = [e for e in verified_entries if e.get("kind") == "cohomomorphism"]

    # Deduplicate verified passing witnesses by (graph_key, canon_sha256)
    unique_by_canon: dict[tuple[str, str], dict[str, Any]] = {}
    for e in passed_entries:
        csha = e.get("canon_sha256")
        if csha:
            key = (e.get("graph_key", "unknown"), csha)
            if key not in unique_by_canon:
                unique_by_canon[key] = e

    # Gate v8 counterexample library coverage table
    best_by_graph: dict[str, dict[str, Any]] = {}
    for e in passed_entries:
        gk = e.get("graph_key")
        m_val = e.get("M")
        if not gk or not isinstance(m_val, int):
            continue
        cur = best_by_graph.get(gk)
        if cur is None or m_val > cur["M"]:
            best_by_graph[gk] = {
                "M": m_val,
                "target_alpha": KNOWN_TARGETS.get(gk, {}).get("alpha"),
                "meets_target": (m_val >= KNOWN_TARGETS[gk]["alpha"]) if gk in KNOWN_TARGETS else None,
                "id": e["id"],
                "worker": e["worker"],
                "path": e["path"],
                "canon_sha256": e.get("canon_sha256"),
                "kind": e["kind"],
            }

    library_coverage = {
        g: {
            "covered": g in best_by_graph,
            "target_alpha": KNOWN_TARGETS.get(g, {}).get("alpha"),
            "best_verified": best_by_graph.get(g),
        }
        for g in EXPECTED_GATE_V8_LIBRARY
    }

    state_counts = Counter(wr["state"] for wr in worker_reports)
    elapsed = round(time.monotonic() - t0, 4)

    result: dict[str, Any] = {
        "schema": "gate_v8_ce_index/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "validator_agent": AGENT_ID,
        "pod": POD_NAME,
        "python_version": sys.version.split()[0],
        "target_workers": TARGET_WORKERS,
        "verification_methods": [
            "Method A: exact Python big-int bitmask (coordinate Z_q^d / adjacency matrix)",
            "Method B: exact vectorized NumPy chunked all-pairs Lee distance / upper-tri adjacency submatrix",
        ],
        "self_tests": self_tests,
        "summary": {
            "workers_total": len(TARGET_WORKERS),
            "workers_missing": state_counts.get("missing", 0),
            "workers_present_empty": state_counts.get("present_empty", 0),
            "workers_present_with_artifacts": state_counts.get("present_with_artifacts", 0),
            "total_witness_entries_found": len(all_entries),
            "verified_entries": len(verified_entries),
            "passed_entries": len(passed_entries),
            "failed_or_unverified_entries": len(failed_entries),
            "cohomomorphisms_verified": len(cohom_entries),
            "cohomomorphisms_passed": sum(1 for c in cohom_entries if c.get("pass")),
            "cross_checks_total": len(all_cross_checks),
            "cross_checks_passed": sum(1 for c in all_cross_checks if c.get("pass")),
            "method_disagreements": len(disagreed_entries),
            "unique_verified_witnesses": len(unique_by_canon),
            "library_graphs_expected": len(EXPECTED_GATE_V8_LIBRARY),
            "library_graphs_covered": sum(1 for v in library_coverage.values() if v["covered"]),
            "library_graphs_missing": [k for k, v in library_coverage.items() if not v["covered"]],
            "elapsed_seconds": elapsed,
        },
        "failed_ids": [e["id"] for e in failed_entries],
        "disagreed_ids": [e["id"] for e in disagreed_entries],
        "cross_checks": all_cross_checks,
        "library_coverage": library_coverage,
        "other_verified_graphs": {
            k: v for k, v in sorted(best_by_graph.items()) if k not in library_coverage
        },
        "worker_reports": worker_reports,
        "witness_index": all_entries,
    }

    INDEX_OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    return 0 if (self_tests["all_pass"] and len(disagreed_entries) == 0 and len(failed_entries) == 0) else 2


if __name__ == "__main__":
    raise SystemExit(main())
