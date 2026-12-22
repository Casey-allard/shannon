"""Shared helpers for Phase82 Pod E w2 n24 structural search."""
from __future__ import annotations
import json, os, time, glob, hashlib
from pathlib import Path
import numpy as np
import n24_lib as L
import n24_search_lib as S
import n24_fast as F

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
STATES = OUT / "states"; LOGS = OUT / "logs"; QUEUE = OUT / "queue"
for d in (OUT, STATES, LOGS, QUEUE):
    d.mkdir(parents=True, exist_ok=True)
IDENT = list(range(24))
BASE_K = F.BASELINE_K24.copy()
BASE_RPHI_STATS = 1.0993884731217403
BASE_RPHI_CPP = None  # set by prepare on baseline if needed


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def save_json(path, obj):
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def load_json(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception:
        return default


def log(role, *a):
    print(f"[{time.strftime('%H:%M:%S')}][{role}]", *a, flush=True)


def make_struct_cache(K):
    E = F.make_E(K)
    return E, [F.make_struct(E[j]) for j in range(24)]


def prepare(K, with_structs=False, reuse=None):
    """Build canonical point from arbitrary K (rank8 required); returns None if rank<8."""
    rr = F.canonical(K)
    if rr is None:
        return None
    R, piv = rr
    if reuse is not None:
        D, wt, fo, rphi = reuse["D"], reuse["wt"], reuse["fo"], reuse["rphi"]
        cache = F.HalfCache(R)
    else:
        cache = F.HalfCache(R)
        D, wt = F.match_D(cache.ksL, cache.oL, cache.ksR, cache.oR)
        fo = F.FastOrder(D, wt)
        rphi = fo.rphi(IDENT)
    pt = {"K": R, "piv": piv, "D": D, "wt": wt, "fo": fo, "rphi": float(rphi),
          "cache": cache, "E": None, "structs": None}
    if with_structs:
        ensure_structs(pt)
    return pt


def ensure_structs(pt):
    if pt["structs"] is None:
        pt["E"], pt["structs"] = make_struct_cache(pt["K"])


def propose(base, j, v, counts=None):
    """Evaluate replacement of column j by K[:,j]+v; returns candidate dict or None."""
    K2 = base["K"].copy()
    K2[:, j] = (K2[:, j] + np.asarray(v, dtype=np.int64)) % 7
    rr = F.canonical(K2)
    if rr is None:
        if counts is not None:
            counts["rank_fail"] = counts.get("rank_fail", 0) + 1
        return None
    D, wt = F.buildD_cached(K2, j, base["cache"])
    if len(D) == 0:
        return None
    fo = F.FastOrder(D, wt)
    rphi = fo.rphi(IDENT)
    return {"K": rr[0], "piv": rr[1], "D": D, "wt": wt, "fo": fo,
            "rphi": float(rphi), "changed_col": int(j),
            "replaced_v": [int(x) for x in np.asarray(v).tolist()]}


def adopt(cand, with_structs=True):
    """Turn candidate dict into a base point (rebuild half cache and structs)."""
    pt = {"K": cand["K"], "piv": cand["piv"], "D": cand["D"], "wt": cand["wt"],
          "fo": cand["fo"], "rphi": cand["rphi"], "cache": F.HalfCache(cand["K"]),
          "E": None, "structs": None}
    if with_structs:
        ensure_structs(pt)
    return pt


def full_record(pt_or_cand, extra=None):
    """Full exact float stats record from a point/candidate."""
    D = pt_or_cand["D"]; wt = pt_or_cand["wt"]
    st = L.stats_from_D(D, wt)
    rec = {"K": [[int(x) for x in row] for row in np.asarray(pt_or_cand["K"]).tolist()],
           "pivots": [int(x) for x in pt_or_cand["piv"]], "D": int(len(D)),
           "R_phi_cpp": float(pt_or_cand["rphi"])}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a", "target", "C_full", "Z"):
        rec[k] = float(st[k])
    if extra:
        rec.update(extra)
    return rec


def key_of(K):
    return hashlib.sha1(np.asarray(K, dtype=np.int8).tobytes()).hexdigest()[:16]


def make_state(role, seed, seconds_budget, extra=None):
    st = {"member": "c7-pod-e/p82-w2", "role": role, "seed": int(seed),
          "seconds_budget": float(seconds_budget), "started": now(),
          "started_epoch": time.time(), "deadline_epoch": time.time() + float(seconds_budget),
          "updated": now(), "updated_epoch": time.time(), "complete": False,
          "baseline_ref": {"R_phi_float": BASE_RPHI_STATS,
                           "R_phi_decimal": "1.0993884731217695325",
                           "D": 23163, "rank": 8, "bad": 0},
          "best": None, "top": [], "counts": {}, "restarts": 0}
    if extra:
        st.update(extra)
    return st


def update_archive(st, rec, cap=8):
    """Insert record into st['top'] sorted by R_phi_cpp; unique by K hash."""
    K = np.array(rec["K"], dtype=np.int64)
    kk = key_of(K)
    top = [r for r in st.get("top", []) if key_of(np.array(r["K"], dtype=np.int64)) != kk]
    top.append(rec)
    top.sort(key=lambda r: r["R_phi_cpp"])
    st["top"] = top[:cap]
    return top


def _extract_Ks(obj, out, depth=0):
    if depth > 8:
        return
    if isinstance(obj, dict):
        if "K" in obj and isinstance(obj["K"], list):
            try:
                K = np.array(obj["K"], dtype=np.int64)
                if K.shape == (8, 24):
                    rp = None
                    for kk in ("R_phi", "Rphi", "rphi", "R_phi_cpp"):
                        if kk in obj and isinstance(obj[kk], (int, float)):
                            rp = float(obj[kk]); break
                    out.append((rp, obj["K"]))
            except Exception:
                pass
        for v in obj.values():
            _extract_Ks(v, out, depth + 1)
    elif isinstance(obj, list):
        for v in obj:
            _extract_Ks(v, out, depth + 1)


def poll_peer_candidates(max_age=None):
    """Scan phase82 pod_e members' outputs for K candidates (w1 peer + all)."""
    base = MEMBER.parent
    cands = []
    try:
        dirs = sorted([p for p in base.glob("c7-e-*/outputs") if p.is_dir()])
    except Exception:
        dirs = []
    for d in dirs:
        for p in list(d.glob("*.json")) + list(d.glob("states/*.json")) + list(d.glob("final/*.json")):
            try:
                sz = p.stat().st_size
                if sz > 8_000_000:
                    continue
                if max_age is not None and time.time() - p.stat().st_mtime > max_age:
                    continue
                obj = load_json(p)
                if obj is None:
                    continue
                _extract_Ks(obj, cands)
            except Exception:
                continue
    return cands


def summarise_state(st):
    b = st.get("best")
    return (f"best_rphi={b['R_phi_cpp'] if b else None} "
            f"best_stats={b['R_phi'] if b else None} D={b['D'] if b else None} "
            f"top={len(st.get('top', []))} counts={st.get('counts')}")
