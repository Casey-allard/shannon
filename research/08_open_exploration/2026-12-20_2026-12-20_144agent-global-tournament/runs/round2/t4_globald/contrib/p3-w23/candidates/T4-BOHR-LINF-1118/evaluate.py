#!/usr/bin/env python3
"""T4-BOHR-LINF-1118 standalone Species-1 evaluator (finite/numerical only).

Metric: t4_bohr_linf_bias_corrected_1118, higher_is_better.
For a 0/1 independent-set indicator x on all 7^d vertices of C_7^{boxtimes d}
with size M, let xhat(chi) = sum_{v in I} omega^{chi.v} be the unnormalised
DFT and define the global non-principal L-infinity Fourier bias

    B_d(I) = max_{chi != 0} |xhat(chi)| / M .

The reported margin at dimension d is the minimum of B_d(I) over the
CORRECTED stored benchmark codes (SYNC_01 E3: d=6 record is M=1118, not 1109):

    d=4: M=108
    d=5: M=367
    d=6: two distinct zero-conflict M=1118 sets
         (d6_stage25_1118.txt and d6_stage25_1118_cycle2.txt; intersection 718,
         union 1518)
    d=7: M=3670 and M=3686

Every record is audited for zero conflict with TWO independent checks:
  (1) rounded FFT autocorrelation r(e) = #{(a,b) in I^2 : b-a=e} at every
      e in {0,+1,-1}^d mod 7 (all 3^d cells must be integers within 1e-6 and
      the nonzero adjacent-pair count must be exactly 0), plus Parseval
      sum_chi |xhat(chi)|^2 = 7^d M;
  (2) an exact integer neighbour-membership check over all 3^d-1 nonzero
      shifts using integer base-7 encoding (no floating point).
The data files are the frozen copies under ./data with pinned sha256 digests.
The whole computation is deterministic and runs in a few seconds.

Prints ONLY one JSON object on stdout.  This is a FINITE-LEVEL DIAGNOSTIC on
fixed record codes: it is NOT a Theta(C7) upper bound, NOT a proof of any
all-d obstruction, and passing the Species-1 gate v6 is provisional only.
"""
from __future__ import annotations

import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
CANDIDATE_ID = "T4-BOHR-LINF-1118"
METRIC_NAME = "t4_bohr_linf_bias_corrected_1118"

RECORDS = (
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "file": "seed_d4_108.txt",
        "sha256": "fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20",
        "source": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "file": "seed_d5_367.txt",
        "sha256": "d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0",
        "source": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1118_d6_stage25",
        "d": 6,
        "M": 1118,
        "kind": "txt_comment",
        "file": "d6_stage25_1118.txt",
        "sha256": "44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a",
        "source": "runs/round1/pod4_witness/data/d6_stage25_1118.txt",
    },
    {
        "name": "M1118_d6_cycle2",
        "d": 6,
        "M": 1118,
        "kind": "txt_comment",
        "file": "d6_stage25_1118_cycle2.txt",
        "sha256": "e66ea0589dfadf592716546e4eef0456afe2bedc4a800e48ce3e61b84f11d1bb",
        "source": "runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json",
        "file": "d7_seed_3670_chiral.json",
        "sha256": "6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806",
        "source": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "file": "seed_d7_3686.txt",
        "sha256": "a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a",
        "source": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
)


def load_record(rec: dict) -> tuple[list[tuple[int, ...]], str, int]:
    """Load one frozen coordinate file, verify its sha256 and basic domain."""
    path = DATA / rec["file"]
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != rec["sha256"]:
        raise ValueError(f"{rec['name']}: sha256 mismatch: {digest} != {rec['sha256']}")
    text = raw.decode("utf-8")
    d = int(rec["d"])
    M = int(rec["M"])
    if rec["kind"] == "json":
        obj = json.loads(text)
        if int(obj.get("d", -1)) != d or int(obj.get("size", -1)) != M:
            raise ValueError(f"{rec['name']}: JSON header d/size mismatch")
        vertices = obj.get("vertices")
        if not isinstance(vertices, list) or len(vertices) != M:
            raise ValueError(f"{rec['name']}: vertex count mismatch")
        pts = []
        for v in vertices:
            if len(v) != d:
                raise ValueError(f"{rec['name']}: vertex width mismatch")
            pts.append(tuple(int(q) for q in v))
    else:
        pts = []
        for lineno, line in enumerate(text.splitlines(), 1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            toks = stripped.split()
            if len(toks) != d:
                raise ValueError(f"{rec['name']}: bad width at line {lineno}: {line!r}")
            pts.append(tuple(int(t) for t in toks))
    if len(pts) != M:
        raise ValueError(f"{rec['name']}: expected M={M}, got {len(pts)}")
    if len(set(pts)) != M:
        raise ValueError(f"{rec['name']}: duplicate points")
    if any(not (0 <= q <= 6) for v in pts for q in v):
        raise ValueError(f"{rec['name']}: coordinate outside 0..6 (no silent mod-7 reduction)")
    return pts, digest, len(raw)


def _encode_base7(points: np.ndarray) -> np.ndarray:
    """Encode integer d-tuples in [0,6]^d as unique integers in [0,7^d)."""
    d = points.shape[1]
    powers = np.array([7 ** j for j in range(d)], dtype=np.int64)
    return (points.astype(np.int64) * powers).sum(axis=1)


def measure_record(rec: dict, pts: list[tuple[int, ...]]) -> dict:
    """Audit zero conflict two ways and return B_d(I) and diagnostics."""
    d = int(rec["d"])
    M = len(pts)
    n = 7 ** d
    zero = (0,) * d

    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    if float(x.sum()) != float(M):
        raise ValueError(f"{rec['name']}: indicator sum mismatch")

    xh = np.fft.fftn(x)
    absxh = np.abs(xh)
    if abs(float(absxh[zero]) - float(M)) > 1e-6:
        raise ValueError(f"{rec['name']}: DC coefficient is not M")

    # Parseval: sum_chi |xhat(chi)|^2 = 7^d * M.
    tot2 = float((absxh * absxh).sum())
    parseval_rel = abs(tot2 - n * M) / (n * M)
    if parseval_rel > 1e-6:
        raise ValueError(f"{rec['name']}: Parseval relative residual {parseval_rel} too large")

    # (1) FFT autocorrelation rounded at every one of the 3^d shifts.
    r = np.fft.ifftn(absxh * absxh).real
    total = 0
    nonint_cells = 0
    max_round_residual = 0.0
    for e in product((0, 1, 6), repeat=d):
        val = float(r[e])
        rv = int(round(val))
        resid = abs(val - rv)
        if resid > max_round_residual:
            max_round_residual = resid
        if resid > 1e-6:
            nonint_cells += 1
        total += rv
    if nonint_cells:
        raise ValueError(f"{rec['name']}: {nonint_cells} non-integer autocorrelation cells")
    adjacent_pairs = (total - M) // 2
    if adjacent_pairs != 0:
        raise ValueError(f"{rec['name']}: code has {adjacent_pairs} adjacent pairs (not independent)")

    # (2) Exact integer neighbour-membership check over all nonzero shifts.
    arr = np.array(pts, dtype=np.int64)
    member = np.zeros(n, dtype=bool)
    member[_encode_base7(arr)] = True
    exact_conflict_hits = 0
    for e in product((0, 1, 6), repeat=d):
        if not any(e):
            continue
        nbr = (arr + np.array(e, dtype=np.int64)) % 7
        exact_conflict_hits += int(member[_encode_base7(nbr)].sum())
    if exact_conflict_hits != 0:
        raise ValueError(f"{rec['name']}: exact integer check found {exact_conflict_hits} conflict hits")

    # Global non-principal L-infinity bias over all 7^d - 1 characters.
    arr_abs = absxh.copy()
    arr_abs[zero] = -1.0
    flat = int(np.argmax(arr_abs))
    mode = tuple(int(i) for i in np.unravel_index(flat, (7,) * d))
    bias = float(absxh.ravel()[flat] / float(M))
    if not (0.0 <= bias <= 1.0 + 1e-12):
        raise ValueError(f"{rec['name']}: bias out of range {bias!r}")

    return {
        "d": d,
        "M": M,
        "bias": bias,
        "argmax_mode": list(mode),
        "adjacent_pairs_fft_rounded": int(adjacent_pairs),
        "exact_integer_conflict_hits": int(exact_conflict_hits),
        "fft_max_round_residual": float(max_round_residual),
        "parseval_relative_residual": float(parseval_rel),
        "zero_conflict": True,
        "sha256": rec["sha256"],
        "source": rec["source"],
    }


def main() -> int:
    per_d: dict[int, list[float]] = {4: [], 5: [], 6: [], 7: []}
    record_out: dict[str, dict] = {}
    loaded: dict[str, set] = {}
    for rec in RECORDS:
        pts, _digest, _size = load_record(rec)
        res = measure_record(rec, pts)
        record_out[rec["name"]] = res
        per_d[int(rec["d"])].append(float(res["bias"]))
        loaded[rec["name"]] = set(pts)
    for d in (4, 5, 6, 7):
        if not per_d[d]:
            raise ValueError(f"no benchmark record at d={d}")
    values = {f"d{d}": float(min(per_d[d])) for d in (4, 5, 6, 7)}

    a = loaded.get("M1118_d6_stage25", set())
    b = loaded.get("M1118_d6_cycle2", set())
    intersection = len(a & b)
    union = len(a | b)
    if intersection == 1118 or union != 1518 or intersection != 718:
        raise ValueError(
            f"corrected d6 M=1118 pair mismatch: intersection={intersection}, union={union} (expected 718/1518)"
        )

    baselines = {f"d{d}": (3.0 / 7.0) ** d for d in (5, 6, 7)}
    out = {
        "candidate_id": CANDIDATE_ID,
        "species": "species1",
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
        "records": record_out,
        "d6_1118_pair": {
            "codes": ["M1118_d6_stage25", "M1118_d6_cycle2"],
            "intersection": int(intersection),
            "union": int(union),
            "distinct": True,
            "both_zero_conflict": True,
        },
        "definition": "B_d(I)=max_{chi != 0} |xhat_I(chi)|/M; value_d = min over the corrected benchmark codes at dimension d; d=6 uses two distinct zero-conflict M=1118 sets (SYNC_01 E3).",
        "baselines_(3/7)^d": baselines,
        "finite_level_only": True,
        "label": "finite-level numerical diagnostic on fixed record codes; NOT a Theta(C7) upper bound and NOT an all-d proof",
    }
    print(json.dumps(out, separators=(",", ":"), allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
