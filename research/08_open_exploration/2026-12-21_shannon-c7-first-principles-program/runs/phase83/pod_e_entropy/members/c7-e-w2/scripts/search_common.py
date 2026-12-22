"""search_common.py -- shared helpers Phase83 Pod E w2 n27 rank9 structural search."""
from __future__ import annotations
import hashlib, json, os, time
from pathlib import Path
import numpy as np
import n27_lib as L
import n27_search_lib as S

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
STATES = OUT / "states"; LOGS = OUT / "logs"; QUEUE = OUT / "queue"
for d in (OUT, STATES, LOGS, QUEUE):
    d.mkdir(parents=True, exist_ok=True)
BASE_K = L.K27_BASELINE.copy()
BASE_FLOAT = 1.2437452145092847   # our double evaluation of the exact baseline
BASE_EXACT_STR = L.BASELINE_RPHI_DEC
BRIEF_FLOAT = L.BASELINE_RPHI_FLOAT
IDENT = list(range(27))
_GENUINE_TOL = 1e-9
_PEER_ROOTS = [MEMBER.parent]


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


def key_of(K):
    return hashlib.sha1(np.asarray(K, dtype=np.int8).tobytes()).hexdigest()[:16]


def make_struct_cache(K, rng=None):
    if rng is None:
        rng = np.random.default_rng(830000)
    E = S.near_bad_sets(K, verbose=False)
    st = []
    for j in range(27):
        st.append(S.feasible_structure(E[j], rng))
    return E, st


def prepare(K, with_structs=False, check_hit=True, rng=None):
    K = np.asarray(K, dtype=np.int64) % 7
    rr = L.canonical(K)
    if rr is None:
        return None
    R, piv = rr
    if check_hit and L.hitting_bad(R) != 0:
        return None
    D, wt = L.build_D(R, piv)
    if D is None or len(D) == 0:
        return None
    fo = L.FastOrder(D, wt)
    rphi = fo.rphi(IDENT)
    pt = {"K": R, "piv": list(piv), "D": D, "wt": wt, "fo": fo, "rphi": float(rphi),
          "E": None, "structs": None}
    if with_structs:
        ensure_structs(pt, rng)
    return pt


def ensure_structs(pt, rng=None):
    if pt["structs"] is None:
        pt["E"], pt["structs"] = make_struct_cache(pt["K"], rng)


def propose(pt, j, v, counts=None, do_hit=False):
    """Replace column j by K[:,j]+v; RREF canonical; exact D + C++ R_phi."""
    K2 = pt["K"].copy()
    K2[:, j] = (K2[:, j] + np.asarray(v, dtype=np.int64)) % 7
    rr = L.canonical(K2)
    if rr is None:
        if counts is not None:
            counts["rank_fail"] = counts.get("rank_fail", 0) + 1
        return None
    R, piv = rr
    if do_hit and L.hitting_bad(R) != 0:
        if counts is not None:
            counts["hit_fail"] = counts.get("hit_fail", 0) + 1
        return None
    D, wt = L.build_D(R, piv)
    if D is None or len(D) == 0:
        return None
    fo = L.FastOrder(D, wt)
    rphi = float(fo.rphi(IDENT))
    return {"K": R, "piv": piv, "D": D, "wt": wt, "fo": fo, "rphi": rphi,
            "changed_col": int(j), "delta_v": [int(x) for x in np.asarray(v).tolist()]}


def adopt(cand, with_structs=True, rng=None):
    pt = {"K": cand["K"], "piv": list(cand["piv"]), "D": cand["D"], "wt": cand["wt"],
          "fo": cand["fo"], "rphi": float(cand["rphi"]), "E": None, "structs": None}
    if with_structs:
        ensure_structs(pt, rng)
    return pt


def full_record(pt, extra=None):
    D = pt["D"]; wt = pt["wt"]
    st = L.stats_from_D(D, wt)
    rec = {"K": [[int(x) for x in row] for row in np.asarray(pt["K"]).tolist()],
           "pivots": [int(x) for x in pt["piv"]], "D": int(len(D)),
           "R_phi_cpp": float(pt["rphi"])}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a", "target", "C_full", "Z"):
        rec[k] = float(st[k])
    if extra:
        rec.update(extra)
    return rec


def make_state(role, seed, seconds_budget, extra=None):
    st = {"member": "c7-pod-e/p83-w2", "role": role, "seed": int(seed),
          "seconds_budget": float(seconds_budget), "started": now(),
          "started_epoch": time.time(), "deadline_epoch": time.time() + float(seconds_budget),
          "updated": now(), "updated_epoch": time.time(), "complete": False,
          "baseline_ref": {"R_phi_float_stats": BASE_FLOAT, "R_phi_brief_float": BRIEF_FLOAT,
                           "R_phi_decimal": BASE_EXACT_STR, "D": 84931, "rank": 9,
                           "bad": 0, "nonzero_codewords": 7 ** 9 - 1},
          "best": None, "top": [], "near": [], "counts": {}, "restarts": 0,
          "current_rphi": None, "current_D": None}
    if extra:
        st.update(extra)
    return st


def update_archive(st, rec, cap=8):
    K = np.array(rec["K"], dtype=np.int64)
    kk = key_of(K)
    top = [r for r in st.get("top", []) if key_of(np.array(r["K"], dtype=np.int64)) != kk]
    top.append(rec)
    top.sort(key=lambda r: r["R_phi_cpp"])
    st["top"] = top[:cap]
    return top


def note_best(st, pt, role, counts, tag="", queue=True):
    b = st.get("best")
    improved = (b is None) or (pt["rphi"] < b["R_phi_cpp"] - _GENUINE_TOL)
    if not improved:
        return False
    rec = full_record(pt, extra={"tag": tag, "role": role, "ts": time.time()})
    st["best"] = rec
    update_archive(st, rec)
    if queue:
        with open(QUEUE / f"{role}.jsonl", "a") as f:
            f.write(json.dumps(rec) + "\n")
    counts["improvements"] = counts.get("improvements", 0) + 1
    log(role, f"NEW BEST rphi={pt['rphi']:.15f} stats={rec['R_phi']:.15f} D={len(pt['D'])} tag={tag}")
    return True


def note_top(st, pt, role, counts, tag=""):
    """Keep rolling top archive (up to 8) by rphi; cheap-ish (only if enters top)."""
    top = st.get("top", [])
    if len(top) >= 8 and pt["rphi"] >= top[-1]["R_phi_cpp"] - 1e-12:
        return False
    rec = full_record(pt, extra={"tag": tag, "role": role, "ts": time.time()})
    update_archive(st, rec)
    if pt["rphi"] < BASE_FLOAT - _GENUINE_TOL:
        st.setdefault("near", [])
        if len(st["near"]) < 40:
            st["near"].append({"K": rec["K"], "R_phi_cpp": pt["rphi"], "D": rec["D"],
                               "tag": tag, "role": role})
    return True


def _extract_Ks(obj, out, depth=0):
    if depth > 10:
        return
    if isinstance(obj, dict):
        if "K" in obj and isinstance(obj["K"], list):
            try:
                K = np.array(obj["K"], dtype=np.int64)
                if K.shape == (9, 27):
                    rp = None
                    for kk in ("R_phi", "Rphi", "rphi", "R_phi_cpp", "R_phi_float"):
                        if kk in obj and isinstance(obj[kk], (int, float)):
                            rp = float(obj[kk]); break
                    out.append((rp, K))
            except Exception:
                pass
        for v in obj.values():
            _extract_Ks(v, out, depth + 1)
    elif isinstance(obj, list):
        for v in obj:
            _extract_Ks(v, out, depth + 1)


def poll_peer_candidates(max_age=None):
    """Scan Phase83 pod_e members' outputs (all except own) for 9x27 K candidates."""
    cands = []
    base = MEMBER.parent
    try:
        dirs = sorted([p for p in base.glob("c7-e-*/outputs") if p.is_dir()])
    except Exception:
        dirs = []
    mydir = (MEMBER / "outputs").resolve()
    paths = []
    for d in dirs:
        try:
            if d.resolve() == mydir:
                continue
        except Exception:
            pass
        paths += list(d.glob("*.json")) + list(d.glob("*.jsonl")) + list(d.glob("states/*.json")) + list(d.glob("queue/*.jsonl"))
    for p in paths:
        try:
            if max_age is not None and time.time() - p.stat().st_mtime > max_age:
                continue
            if p.stat().st_size > 12_000_000:
                continue
            txt = p.read_text()
            if p.suffix == ".jsonl":
                for line in txt.splitlines():
                    try:
                        _extract_Ks(json.loads(line), cands)
                    except Exception:
                        pass
            else:
                _extract_Ks(json.loads(txt), cands)
        except Exception:
            continue
    return cands


def try_peer_poll(st, role, counts, rng, pt, seen):
    """Evaluate peer candidates independently; adopt if genuinely better than pt."""
    cands = poll_peer_candidates(max_age=900)
    bestc = None
    for rp, K in cands:
        kk = key_of(K)
        if kk in seen:
            continue
        seen.add(kk)
        if rp is not None and rp > pt["rphi"] + 0.05:
            continue
        p2 = prepare(K, with_structs=False)
        if p2 is None:
            continue
        counts["poll_evals"] = counts.get("poll_evals", 0) + 1
        if p2["rphi"] < pt["rphi"] - _GENUINE_TOL:
            if bestc is None or p2["rphi"] < bestc["rphi"]:
                bestc = p2
    if bestc is not None:
        counts["peer_improvements"] = counts.get("peer_improvements", 0) + 1
        log(role, "poll adopted rphi", bestc["rphi"], "D", len(bestc["D"]))
        return bestc
    return None
