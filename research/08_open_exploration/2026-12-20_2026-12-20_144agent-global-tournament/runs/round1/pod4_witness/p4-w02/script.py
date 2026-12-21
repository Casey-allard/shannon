#!/usr/bin/env python3
"""p4-w02: exact standalone verification of d=6 candidate witnesses in C_7^{box 6}.

Every input is read from ./witnesses/ (verbatim copies of repository files; sha256
of each copy is reported and equals the source sha256 at copy time).
The conflict check is exact integer arithmetic using Python big-int bitmasks:
for each coordinate j and value a, B[j][a] is the bitmask of vertices with
coordinate a in position j.  The vertices conflicting with u (including u) are
    AND_j ( B[j][u_j-1] | B[j][u_j] | B[j][u_j+1] )   (indices mod 7).
Removing u's own bit and summing popcounts / 2 gives the exact number of
conflicting pairs.  No floating point or numerical solver is used anywhere in
the verification.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import os
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WIT = HERE / "witnesses"
SRC = WIT / "sources"
D = 6

SEED_LOCAL = "seed_d6_1109.txt"
SEED_SOURCE_STAGED = "../data/seed_d6_1109.txt"
SEED_SOURCE_REPO = ("research/08_open_exploration/"
                    "2026-12-20_2026-12-20_144agent-global-tournament/"
                    "runs/round1/pod4_witness/data/seed_d6_1109.txt")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_set_sha256(uniq):
    payload = "\n".join(" ".join(str(x) for x in v) for v in sorted(uniq))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def verify_rows(rows, raw_parse_errors=0):
    """Exact verification of a parsed list of candidate vertices (tuples/lists)."""
    n_rows = len(rows)
    seen = {}
    uniq = []
    dup_examples = []
    dups = 0
    bad_arity_or_type = []
    for idx, r in enumerate(rows):
        if isinstance(r, (list, tuple)):
            rr = tuple(r)
        else:
            bad_arity_or_type.append({"index": idx, "reason": "not_a_vector", "raw": repr(r)[:80]})
            continue
        if len(rr) != D or any((not isinstance(x, (int, np.integer))) for x in rr):
            bad_arity_or_type.append({"index": idx, "reason": "wrong_arity_or_non_integer",
                                      "raw": [str(x) for x in rr][:12]})
            continue
        t = tuple(int(x) for x in rr)
        if t in seen:
            dups += 1
            if len(dup_examples) < 5:
                dup_examples.append({"index": idx, "first_index": seen[t], "vertex": list(t)})
        else:
            seen[t] = idx
            uniq.append(t)
    M = len(uniq)
    out_of_range = [{"vertex_index": i, "vertex": list(v)} for i, v in enumerate(uniq)
                    if any(x < 0 or x >= 7 for x in v)]
    valid = [v for v in uniq if all(0 <= x < 7 for x in v)]
    Mv = len(valid)
    B = [[0] * 7 for _ in range(D)]
    for i, v in enumerate(valid):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << Mv) - 1
    conf_2x = 0
    conflict_examples = []
    for i, u in enumerate(valid):
        mask = full
        for j in range(D):
            x = u[j]
            mask &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        mask &= ~(1 << i)
        c = mask.bit_count()
        if c:
            conf_2x += c
            if len(conflict_examples) < 5:
                k = (mask & -mask).bit_length() - 1
                v = valid[k]
                conflict_examples.append({
                    "u": list(u), "v": list(v),
                    "diff_mod7": [(v[j] - u[j]) % 7 for j in range(D)],
                })
    assert conf_2x % 2 == 0
    conflicts = conf_2x // 2
    parse_errors = raw_parse_errors + len(bad_arity_or_type)
    passed = (parse_errors == 0 and dups == 0 and len(out_of_range) == 0
              and conflicts == 0 and M > 0)
    out = {
        "parsed_rows": n_rows,
        "parsed_unique_M": M,
        "duplicates": dups,
        "duplicates_first": dup_examples,
        "out_of_range": len(out_of_range),
        "out_of_range_first": out_of_range[:3],
        "parse_errors": parse_errors,
        "parse_errors_first": bad_arity_or_type[:3],
        "pairs_checked_C_M_2": Mv * (Mv - 1) // 2,
        "conflicting_pairs": conflicts,
        "conflicts_first": conflict_examples,
        "pass": bool(passed),
        "rate_M_1_over_6": (M ** (1.0 / D)) if M else None,
        "canonical_set_sha256": canonical_set_sha256(uniq) if (M and len(out_of_range) == 0) else None,
    }
    return out


def parse_int(s):
    try:
        return int(s)
    except Exception:
        return None


def read_txt_coords(path: Path):
    rows = []
    errors = []
    for lineno, raw in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) != D:
            errors.append({"line": lineno, "reason": "wrong_arity", "raw": raw[:100]})
            continue
        vals = [parse_int(x) for x in parts]
        if any(v is None for v in vals):
            errors.append({"line": lineno, "reason": "non_integer", "raw": raw[:100]})
            continue
        rows.append(tuple(vals))
    return rows, len(errors)


def read_txt_base7_be(path: Path):
    """Decode one big-endian base-7 integer per line into D digits (little-endian digit order reversed)."""
    rows = []
    errors = []
    for lineno, raw in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) != 1:
            errors.append({"line": lineno, "reason": "not_single_integer", "raw": raw[:100]})
            continue
        t = parse_int(parts[0])
        if t is None or t < 0:
            errors.append({"line": lineno, "reason": "non_integer", "raw": raw[:100]})
            continue
        v = [0] * D
        for k in range(D - 1, -1, -1):
            v[k] = t % 7
            t //= 7
        if t != 0:
            errors.append({"line": lineno, "reason": "more_than_D_base7_digits", "raw": raw[:100]})
            continue
        rows.append(tuple(v))
    return rows, len(errors)


def declared_from_text_filename(fn: str, rel_path: str = ""):
    """Return (declared_M_or_None, declared_from, filename_label_M_or_None)."""
    # Explicit size declarations always win, even if the name also contains 'from'.
    m = re.search(r"(?:^|_)M(\d+)(?:\.|_|$)", fn)
    if m:
        v = int(m.group(1))
        return v, "filename M size token", v
    m = re.search(r"sz(\d+)", fn, re.I)
    if m:
        v = int(m.group(1))
        return v, "filename sz size token", v
    m = re.search(r"seed_d6_(\d+)\.txt$", fn)
    if m:
        v = int(m.group(1))
        return v, "filename seed size token", v
    # Trailing four-digit token: a size in stage22 cycle1 naming, otherwise usually a
    # source/mask/family label (and names with 'from' or '_fc' explicitly label a source/slice).
    m = re.search(r"_(\d{4})\.txt$", fn)
    if m:
        label = int(m.group(1))
        if "from" in fn or re.search(r"_fc\d", fn):
            return None, "not declared (filename number is a source/slice label)", label
        if "/stage22/cycle1/" in rel_path:
            return label, "filename size token (stage22 cycle1 naming)", label
        return None, "not declared (number is a name/mask label; see filename_label_M)", label
    # Any remaining embedded number is only a weak filename label.
    m = re.search(r"_(?:M)?(\d{4})\b", fn)
    label = int(m.group(1)) if m else None
    return None, "not declared in filename", label

DELTAS_3POW6 = [dv for dv in itertools.product((-1, 0, 1), repeat=D) if any(x != 0 for x in dv)]


def orthogonal_neighborhood_conflict_count(rows):
    """Independent exact method: enumerate all 3^6-1 nonzero neighbor offsets of each vertex."""
    verts = set(map(tuple, rows))
    c = 0
    for u in verts:
        for dv in DELTAS_3POW6:
            v = tuple((u[j] + dv[j]) % 7 for j in range(D))
            if v in verts:
                c += 1
    assert c % 2 == 0
    return c // 2


def main():
    # Index the local metadata feed files by basename (used only for JSON index decoding).
    meta_by_basename = {}
    for p in sorted(SRC.rglob("*.meta.json")):
        meta_by_basename[p.name] = p

    rows_out = []
    raw_rows_by_id = {}
    excluded_aux = []
    meta_used = set()

    def add_row(local_path: Path, source: str, fmt: str, rows, decl_M, decl_from,
                role="witness_candidate", array_path=None, notes=None,
                parse_errors=0, filename_label_M=None, sha_override=None):
        v = verify_rows(rows, raw_parse_errors=parse_errors)
        rec = {
            "id": len(rows_out),
            "source": source,
            "local_copy": str(local_path.relative_to(WIT)).replace(os.sep, "/"),
            "format": fmt,
            "array_path": array_path,
            "role": role,
            "declared_M": decl_M,
            "declared_from": decl_from,
            "filename_label_M": filename_label_M,
            "sha256": sha_override or sha256_file(local_path),
        }
        rec.update(v)
        rec["rate_is_lower_bound_for_record"] = bool(v["pass"]) and role == "witness_candidate"
        if decl_M is not None:
            rec["declared_vs_verified_M_mismatch"] = (decl_M != v["parsed_unique_M"])
        else:
            rec["declared_vs_verified_M_mismatch"] = None
        rec["notes"] = notes or ""
        rows_out.append(rec)
        raw_rows_by_id[rec["id"]] = rows
        return rec

    # ---------- 1. staged seed ----------
    seed_path = WIT / SEED_LOCAL
    rows, errs = read_txt_coords(seed_path)
    add_row(seed_path, SEED_SOURCE_STAGED, "txt: six whitespace-separated ints per line",
            rows, 1109, "staged data README and filename (expected M=1109)",
            role="witness_candidate", notes="mandatory seed for p4-w02; repo mirror: " + SEED_SOURCE_REPO,
            parse_errors=errs)

    # ---------- 2. all .txt candidates under witnesses/sources ----------
    # WIT_STRIKE1 is base-7 encoded; everything else is plain 6-int-per-line coordinates.
    for p in sorted(SRC.rglob("*.txt")):
        rel_src = "research/" + str(p.relative_to(SRC)).replace(os.sep, "/")
        fn = p.name
        if "WIT_STRIKE1_D6_FINAL" in fn:
            rows, errs = read_txt_base7_be(p)
            add_row(p, rel_src, "txt: one big-endian base-7 integer per line (decoded to 6 digits)",
                    rows, 1102, "filename sz1102", parse_errors=errs)
            continue
        rows, errs = read_txt_coords(p)
        # charter_p3 cloud / is files: declared sizes live in sibling JSON metadata
        if fn.startswith("p3b_d6_") and (fn.endswith("_cloud.txt") or fn.endswith("_is.txt")):
            if fn.endswith("_cloud.txt"):
                stem = fn[:-len("_cloud.txt")]
                role = "cloud_candidate (not an independent set by construction)"
            else:
                stem = fn[:-len("_is.txt")]
                role = "witness_candidate (purified IS extracted from the cloud)"
            jp = p.parent / (stem + ".json")
            j = json.loads(jp.read_text()) if jp.exists() else {}
            if fn.endswith("_cloud.txt"):
                decl = j.get("M")
                dfrom = "sibling JSON field M (cloud target size)"
                note = ("cloud file; sibling JSON best_IS_size=%r" % j.get("best_IS_size"))
            else:
                decl = j.get("best_IS_size")
                dfrom = "sibling JSON field best_IS_size"
                note = "purified independent set; sibling JSON M(cloud)=%r" % j.get("M")
            add_row(p, rel_src, "txt: six whitespace-separated ints per line", rows,
                    decl, dfrom, role=role, parse_errors=errs, notes=note)
            continue
        # stage12 plan_a1 seed mirror, etc.
        decl, dfrom, label = declared_from_text_filename(fn, rel_src)
        role = "witness_candidate"
        note = ""
        if fn == "seed_d6_1109.txt":
            decl, dfrom, label = 1109, "filename and staged seed expectation", 1109
            note = "repository mirror of the d=6 seed"
        elif decl is None and label is not None:
            note = ("filename size-like token %d is a source/slice label; verified M=%d"
                    % (label, len(set(map(tuple, rows)))))
        add_row(p, rel_src, "txt: six whitespace-separated ints per line", rows,
                decl, dfrom, role=role, parse_errors=errs,
                filename_label_M=label, notes=note)

    # ---------- 3. .npy candidates ----------
    for p in sorted(SRC.rglob("*.npy")):
        rel_src = "research/" + str(p.relative_to(SRC)).replace(os.sep, "/")
        a = np.load(p, allow_pickle=False)
        if a.ndim != 2 or a.shape[1] != D:
            excluded_aux.append({"source": rel_src, "reason": "npy shape is not (N,6)"})
            continue
        rows = a.tolist()
        add_row(p, rel_src, "npy int8 array shape (%d,6)" % a.shape[0], rows,
                int(a.shape[0]), "npy shape rows", parse_errors=0,
                notes="witness_*.npy from bragg6-f1f3-dual checks")

    # ---------- 4. .json candidates ----------
    for p in sorted(SRC.rglob("*.json")):
        rel = str(p.relative_to(SRC)).replace(os.sep, "/")
        if p.name.endswith(".meta.json") or "/feeds/" in "/" + rel:
            continue  # solver metadata feeds: decoding tables only, not candidates
        rel_src = "research/" + rel
        fn = p.name
        if fn.startswith("p3b_d6_") and fn.endswith(".json"):
            continue  # sibling metadata for the charter_p3 cloud/is txt candidates
        data = json.loads(p.read_text(encoding="utf-8"))

        # stage16 shared handoffs: d6 list of raw clouds and purified independent sets
        if isinstance(data, dict) and isinstance(data.get("d6"), list):
            for i, e in enumerate(data["d6"]):
                if not isinstance(e, dict) or e.get("d") != 6:
                    continue
                for key, declkey, role in (("raw_pts", "M_target", "raw_cloud_candidate (not an independent set)"),
                                             ("purified_pts", "best_purified_size", "witness_candidate (purified IS)")):
                    if isinstance(e.get(key), list):
                        note = "tag=%r" % e.get("tag")
                        if key == "raw_pts":
                            note += "; meta best_raw_edges=%r" % e.get("best_raw_edges")
                        add_row(p, rel_src, "json: d6[%d].%s (6-int coordinate lists)" % (i, key),
                                e[key], e.get(declkey), "JSON field d6[%d].%s" % (i, declkey),
                                role=role, array_path=".d6[%d].%s" % (i, key), notes=note)
            continue

        # stage36 receipts: wp21_verified_raw_witnesses -> d6 entries have .words
        if isinstance(data, dict) and isinstance(data.get("wp21_verified_raw_witnesses"), dict):
            for k, e in data["wp21_verified_raw_witnesses"].items():
                if isinstance(e, dict) and e.get("n") == 6 and isinstance(e.get("words"), list):
                    note = "receipt label %r" % k
                    if "1118" in k and e.get("M") != 1118:
                        note += "; family label contains 1118 (parent box) but M=%r" % e.get("M")
                    add_row(p, rel_src, "json: wp21_verified_raw_witnesses[%r].words" % k,
                            e["words"], e.get("M"), "JSON field wp21_verified_raw_witnesses.M",
                            role="witness_candidate",
                            array_path=".wp21_verified_raw_witnesses[%r].words" % k, notes=note)
            continue

        # h6_port_d6_h49_best.json: two explicit 1029-point port sets in ports.B / ports.N
        if isinstance(data, dict) and isinstance(data.get("ports"), dict) \
           and isinstance(data["ports"].get("B"), list):
            for key in ("B", "N"):
                arr = data["ports"].get(key)
                if isinstance(arr, list) and arr and isinstance(arr[0], list):
                    add_row(p, rel_src, "json: ports.%s (6-int coordinate lists)" % key,
                            arr, data.get("lifted_lb_vartheta"),
                            "JSON field lifted_lb_vartheta (= lifted port count)",
                            role="witness_candidate", array_path=".ports.%s" % key,
                            notes="H6 port lift; quotient_counts=%r lifted_counts=%r"
                                  % (data.get("quotient_counts"), data.get("lifted_counts")))
            continue

        # stage26 d6_best_coords
        if isinstance(data, dict) and isinstance(data.get("d6_best_coords"), list):
            add_row(p, rel_src, "json: d6_best_coords (6-int coordinate lists)",
                    data["d6_best_coords"], data.get("d6_ils_size"),
                    "JSON field d6_ils_size", role="witness_candidate",
                    array_path=".d6_best_coords")
            continue

        # indexed JSON witnesses: vertex_ids or orbit_ids decoded with sibling feed metadata
        if isinstance(data, dict) and ("vertex_ids" in data or "orbit_ids" in data) and "qgraph" in data:
            qbase = os.path.basename(data["qgraph"]).replace(".qgraph", ".meta.json")
            if qbase not in meta_by_basename:
                raise RuntimeError("missing meta for %s: %s" % (p, qbase))
            meta_path = meta_by_basename[qbase]
            meta_used.add(str(meta_path))
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            if "vertex_ids" in data:
                ids = [int(x) for x in data["vertex_ids"]]
                if isinstance(meta.get("vertices"), list):
                    verts = meta["vertices"]
                    if any(i < 0 or i >= len(verts) for i in ids):
                        bad = [i for i in ids if i < 0 or i >= len(verts)]
                        rows = []
                        errs = len(bad)
                    else:
                        rows = [verts[i] for i in ids]
                        errs = 0
                    fmt = "json: vertex_ids -> feed meta.vertices (%d entries)" % len(verts)
                    apath = ".vertex_ids"
                elif isinstance(meta.get("V_A"), list) and isinstance(meta.get("V_B"), list):
                    nB = int(meta["nB"]); VA = meta["V_A"]; VB = meta["V_B"]
                    rows = []; errs = 0
                    for i in ids:
                        if i < 0 or i // nB >= len(VA) or i % nB >= len(VB):
                            errs += 1
                            continue
                        rows.append(list(VA[i // nB]) + list(VB[i % nB]))
                    fmt = "json: vertex_ids -> feed meta V_A[id//nB] + V_B[id%%nB] (nA=%d,nB=%d)" % (len(VA), nB)
                    apath = ".vertex_ids"
                else:
                    raise RuntimeError("unrecognised meta structure for %s" % meta_path)
                decl = data.get("size", data.get("total_weight", data.get("n_selected")))
                dfrom = "JSON field size/total_weight/n_selected"
                notes = "feed meta file: %s" % meta_path.name
                if qbase not in [os.path.basename(x) for x in meta_used]:
                    pass
                add_row(p, rel_src, fmt, rows, decl, dfrom, role="witness_candidate",
                        array_path=apath, notes=notes, parse_errors=errs)
            else:
                ids = [int(x) for x in data["orbit_ids"]]
                orbits = meta["orbits"]
                rows = []; errs = 0
                for oid in ids:
                    if oid < 0 or oid >= len(orbits):
                        errs += 1
                        continue
                    rows.extend([list(q) for q in orbits[oid]])
                add_row(p, rel_src,
                        "json: orbit_ids -> feed meta.orbits[orbit_ids] expanded (n_orbits selected=%d)" % len(ids),
                        rows, data.get("total_weight"),
                        "JSON field total_weight", role="witness_candidate",
                        array_path=".orbit_ids",
                        notes="feed meta file: %s; meta n_orbs=%d" % (meta_path.name, len(orbits)),
                        parse_errors=errs)
            continue

        # stage12 decoded JSONs: words
        if isinstance(data, dict) and isinstance(data.get("words"), list) and data.get("d") == 6:
            add_row(p, rel_src, "json: words (6-int coordinate lists)", data["words"],
                    data.get("M"), "JSON field M", role="witness_candidate",
                    array_path=".words")
            continue

        # direct vertices JSONs
        if isinstance(data, dict) and isinstance(data.get("vertices"), list) and data["vertices"]:
            if fn == "witness_c3_c7_d6.json":
                # stage20 pure C7^6 witness: vertices are [h, [x1..x6]] with h=0 (K1 x C7^6)
                rows = [v[1] for v in data["vertices"] if isinstance(v, list) and len(v) == 2]
                errs = len(data["vertices"]) - len(rows)
                add_row(p, rel_src, "json: vertices[i][1] (K1 x C7^6 coordinate pairs)",
                        rows, data.get("size"), "JSON field size",
                        role="witness_candidate", array_path=".vertices[*][1]", parse_errors=errs,
                        notes="graph=%r" % data.get("graph"))
                continue
            v0 = data["vertices"][0]
            if isinstance(v0, list) and len(v0) == D:
                add_row(p, rel_src, "json: vertices (6-int coordinate lists)", data["vertices"],
                        data.get("size"), "JSON field size", role="witness_candidate",
                        array_path=".vertices")
                bc = data.get("best_chiral")
                if isinstance(bc, dict) and isinstance(bc.get("vertices"), list):
                    add_row(p, rel_src, "json: best_chiral.vertices (6-int coordinate lists)",
                            bc["vertices"], bc.get("size"), "JSON field best_chiral.size",
                            role="witness_candidate", array_path=".best_chiral.vertices",
                            notes="nested chiral solution alongside top-level vertices")
                continue
        excluded_aux.append({"source": rel_src,
                             "reason": "JSON structure not classified as a d=6 coordinate candidate"})

    # ---------- 5. summary ----------
    pass_rows = [r for r in rows_out if r["pass"]]
    fail_rows = [r for r in rows_out if not r["pass"]]
    max_M = max((r["parsed_unique_M"] for r in rows_out if r["pass"]), default=0)
    record_rows = [r for r in pass_rows if r["parsed_unique_M"] == max_M]
    max_distinct = {}
    for r in record_rows:
        max_distinct.setdefault(r["canonical_set_sha256"], []).append(
            {"source": r["source"], "array_path": r["array_path"], "local_copy": r["local_copy"]})
    mism = [{"source": r["source"], "array_path": r["array_path"],
             "declared_M": r["declared_M"], "parsed_unique_M": r["parsed_unique_M"],
             "role": r["role"]}
            for r in rows_out if r.get("declared_vs_verified_M_mismatch")]
    # passing sets grouped by canonical identity (helps identify duplicate witness sets)
    by_canon = {}
    for r in pass_rows:
        by_canon.setdefault(r["canonical_set_sha256"], []).append(r)
    duplicate_content_groups = []
    for h, grp in by_canon.items():
        if len(grp) > 1:
            duplicate_content_groups.append({
                "canonical_set_sha256": h,
                "M": grp[0]["parsed_unique_M"],
                "n_files_or_arrays": len(grp),
                "members": [{"source": g["source"], "array_path": g["array_path"]} for g in grp],
            })
    duplicate_content_groups.sort(key=lambda g: (-g["M"], g["canonical_set_sha256"]))

    # clouds: compare raw-cloud conflict counts against their own metadata when available
    cloud_notes = []
    for r in fail_rows:
        if "cloud" in r["role"]:
            cloud_notes.append({
                "source": r["source"], "array_path": r["array_path"],
                "role": r["role"], "parsed_unique_M": r["parsed_unique_M"],
                "conflicting_pairs": r["conflicting_pairs"],
                "declared_M": r["declared_M"],
            })

    excluded_aux.extend([
        {"source": "research/02_discovery_stages/stage20/engines/witness_c1_c7c_d6.json",
         "reason": "graph is K1 x (C_7^c)^6 (complement graph), not an independent set in C_7^6"},
        {"source": "research/02_discovery_stages/stage20/engines/witness_c1_c7c_d6_H6_CHAMPION.json",
         "reason": "realisation for (C_7^c)^6; its B/N/A/D/H/V arrays are complement-graph letter tokens (B/N each show 8 conflicts when interpreted in C_7^6)"},
        {"source": "research/02_discovery_stages/stage20/engines/witness_c1_c7c_d6_H6_best.json",
         "reason": "left/right letter tokens for (C_7^c)^6, not a C_7^6 independent set"},
        {"source": "research/02_discovery_stages/stage20/engines/witness_c2_wd_c7c_d6_M73_b1_CHAMPION.json",
         "reason": "complement-graph (C_7^c)^6 realisation letters, not a C_7^6 independent set"},
        {"source": "research/02_discovery_stages/stage20/engines/witness_c2_wd_c7c_d6_M73_methB_b2_CHAMPION.json",
         "reason": "complement-graph (C_7^c)^6 realisation letters, not a C_7^6 independent set"},
        {"source": "research/02_discovery_stages/stage20/engines/witness_c1_c7c_d6_M73_lifted.json",
         "reason": "73-vertex witness for (C_7^c)^6, not C_7^6"},
        {"source": "research/02_discovery_stages/stage20/engines/witness_c1_c7c_d6_seeded73.json",
         "reason": "73-vertex witness for (C_7^c)^6, not C_7^6"},
        {"source": "research/02_discovery_stages/stage20/engines/witness_c2_c7c_d6_v2.json",
         "reason": "66-vertex witness for (C_7^c)^6, not C_7^6"},
        {"source": "research/02_discovery_stages/stage20/engines/witness_c2_c5_c7_d6.json",
         "reason": "mixed graph C5 x C_7^6 (2577 vertices with first coordinate in Z_5), not a pure C_7^6 witness"},
        {"source": "research/02_discovery_stages/stage20/engines/witness_c1_c5_c7c_d*.json",
         "reason": "mixed/complement-graph witnesses, not pure C_7^6"},
        {"source": "research/04_specialized_attacks/stage25_theta_c7/primal/c5_c7_5_*champion.json",
         "reason": "C5 x C_7^5 mixed-graph vertices (6 entries: h in Z_5 + 5 coords), not pure C_7^6"},
        {"source": "research/04_specialized_attacks/stage25_theta_c7/primal/c5_c7_6_strike_b2_champion.json",
         "reason": "C5 x C_7^6 mixed-graph vertices (first coordinate in Z_5), not pure C_7^6"},
        {"source": "research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track2/quotients/d6_F33_ord6.json",
         "reason": "canon_reps are quotient canonical representatives, not an independent set (3,109,596 C_7^6 conflicts)"},
        {"source": "research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track2/quotients/d6_F33_ltimes_L1_ord42.json",
         "reason": "canon_reps are quotient canonical representatives, not an independent set (120,589 C_7^6 conflicts)"},
        {"source": "research/02_discovery_stages/stage12/plan_a2_orbits/results/*.reps, *.gens, P_*.txt, coset_d6_k2.txt, scan_d6_k2_dd3.txt",
         "reason": "orbit/generator/packed search descriptors, not explicit complete coordinate witness files"},
        {"source": "research/02_discovery_stages/stage22/cycle2/feeds/*.qgraph and *.meta.json; stage23/cycle1/feeds/*",
         "reason": "solver feed graphs and decoding metadata; meta.vertices/meta.orbits are used only to decode the JSON witnesses that reference them"},
        {"source": "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/*d6*.json",
         "reason": "continuous seed metadata only (soft seeds with n_colliding_pairs>0); no explicit coordinate witness array, referenced NPZ files are not present"},
        {"source": "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_*.txt",
         "reason": "d=5 encoded seeds (367 integers in Z_7^5), not d=6"},
        {"source": "research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/r6_mats_for_cpp.txt",
         "reason": "matrix rows false-positive in coordinate sniff (102 arity-6 lines, 18 other lines), not a witness"},
        {"source": "research/08_open_exploration/2026-12-19_haemers-minrank-stage38-continuous/checks/continuous_m1120_d6_results.json; .../d6_band*_cpsat.json; .../d6_1d_sweep.json",
         "reason": "result/configuration JSONs with no explicit coordinate witness arrays"},
        {"source": "research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/...; stage31/stage32 receipts",
         "reason": "unrelated 6-tuples (edges/xi vectors), not C_7^6 independent sets"},
        {"source": "../p4-w*/ scratch directories (other workers) and other pods' round1 directories",
         "reason": "excluded by Round-1 isolation and because they are working copies rather than repository witness sources"},
    ])

    table = []
    for r in rows_out:
        table.append({
            "id": r["id"],
            "source": r["source"],
            "format": r["format"],
            "array_path": r["array_path"],
            "role": r["role"],
            "declared_M": r["declared_M"],
            "declared_from": r["declared_from"],
            "filename_label_M": r["filename_label_M"],
            "parsed_unique_M": r["parsed_unique_M"],
            "parsed_rows": r["parsed_rows"],
            "duplicates": r["duplicates"],
            "out_of_range": r["out_of_range"],
            "parse_errors": r["parse_errors"],
            "conflicting_pairs": r["conflicting_pairs"],
            "pairs_checked_C_M_2": r["pairs_checked_C_M_2"],
            "pass": r["pass"],
            "sha256": r["sha256"],
            "rate_M_1_over_6": r["rate_M_1_over_6"],
            "canonical_set_sha256": r["canonical_set_sha256"],
            "conflicts_first": r["conflicts_first"],
            "notes": r["notes"],
        })

    # Orthogonal exact cross-check on a handful of representative rows
    cross_ids = [0]
    # one representative of each distinct maximum-size (1118) set
    seen_canon = set()
    for r in rows_out:
        if r["pass"] and r["parsed_unique_M"] == max_M and r["canonical_set_sha256"] not in seen_canon:
            seen_canon.add(r["canonical_set_sha256"])
            cross_ids.append(r["id"])
    # one explicit requested stage22 cycle-1 text witness (M=1108)
    for r in rows_out:
        if r["source"].endswith("witness_func_d6_from1109_M1108.txt"):
            cross_ids.append(r["id"]); break
    # one JSON witness decoded via feed metadata (WLxWL from1108 -> M=1108)
    for r in rows_out:
        if r["source"].endswith("witness_wa_c2_d6_WLxWL_15625v_from1108.json"):
            cross_ids.append(r["id"]); break
    # one failed cloud
    first_fail = next((r["id"] for r in rows_out if not r["pass"] and "cloud" in r["role"]), None)
    if first_fail is not None:
        cross_ids.append(first_fail)
    cross_checks = []
    for cid in dict.fromkeys(cross_ids):
        r = rows_out[cid]
        rows_for_cross = raw_rows_by_id[cid]
        # use unique valid rows exactly as in bitmask check
        uniq = []
        seen = set()
        for x in rows_for_cross:
            t = tuple(int(y) for y in x)
            if t not in seen:
                seen.add(t); uniq.append(t)
        uniq = [t for t in uniq if all(0 <= y < 7 for y in t)]
        nh = orthogonal_neighborhood_conflict_count(uniq)
        cross_checks.append({
            "id": cid, "source": r["source"], "array_path": r["array_path"],
            "bitmask_conflicting_pairs": r["conflicting_pairs"],
            "orthogonal_3pow6_neighborhood_conflicts": nh,
            "match": bool(nh == r["conflicting_pairs"]),
            "M": r["parsed_unique_M"],
        })
        assert nh == r["conflicting_pairs"], "cross-check mismatch on row %d" % cid

    result = {
        "agent": "p4-w02",
        "pod": "pod4_witness",
        "assignment": "Exact standalone verification of d=6 record witnesses and all other d=6 candidate witness coordinate files",
        "status": "computer-assisted (exact arithmetic)",
        "d": 6,
        "graph": "C_7^{boxtimes 6}, vertices in Z_7^6; conflict iff every coordinate difference is in {0,1,6} mod 7",
        "method": "standalone exact integer bitmask conflict verifier (Python big ints), no floating point in verification",
        "inputs_root": "pod4_witness/p4-w02/witnesses/ (all copies byte-identical to repository sources; sha256 per row)",
        "n_input_files_copied": sum(1 for _ in SRC.rglob("*") if _.is_file()) + 1,
        "seed": rows_out[0],
        "summary": {
            "total_candidate_rows": len(rows_out),
            "passed_zero_conflict_unique_in_range": len(pass_rows),
            "failed": len(fail_rows),
            "failed_breakdown": {
                "cloud_files_with_conflicts": sum(1 for r in fail_rows if "cloud" in r["role"]),
                "other_failures": [{"source": r["source"], "array_path": r["array_path"],
                                    "role": r["role"], "conflicting_pairs": r["conflicting_pairs"],
                                    "duplicates": r["duplicates"], "out_of_range": r["out_of_range"]}
                                   for r in fail_rows if "cloud" not in r["role"]],
            },
            "max_verified_M": max_M,
            "max_rate_M_1_over_6": (max_M ** (1.0 / D)) if max_M else None,
            "max_verified_M_distinct_sets": len(max_distinct),
            "max_verified_M_rows": [{"source": r["source"], "array_path": r["array_path"],
                                     "declared_M": r["declared_M"], "parsed_unique_M": r["parsed_unique_M"],
                                     "sha256": r["sha256"], "rate_M_1_over_6": r["rate_M_1_over_6"]}
                                    for r in record_rows],
            "max_verified_M_distinct_set_groups": max_distinct,
            "seed_declared_expected_M": 1109,
            "seed_verified_M": rows_out[0]["parsed_unique_M"],
            "seed_matches_expected": bool(rows_out[0]["pass"] and rows_out[0]["parsed_unique_M"] == 1109),
            "declared_vs_verified_M_mismatches": mism,
            "filename_label_vs_verified_M_differences": [
                {"source": r["source"], "filename_label_M": r["filename_label_M"],
                 "parsed_unique_M": r["parsed_unique_M"], "declared_M": r["declared_M"],
                 "notes": r["notes"]}
                for r in rows_out
                if r["filename_label_M"] is not None and r["filename_label_M"] != r["parsed_unique_M"]
            ],
            "passing_size_histogram": {str(m): sum(1 for r in pass_rows if r["parsed_unique_M"] == m)
                                       for m in sorted(set(r["parsed_unique_M"] for r in pass_rows), reverse=True)},
            "duplicate_content_groups_pass": duplicate_content_groups[:20],
            "n_duplicate_content_groups_pass": len(duplicate_content_groups),
        },
        "cloud_and_failed_candidates": cloud_notes,
        "declared_vs_verified_M_mismatch_rows": [r for r in rows_out if r.get("declared_vs_verified_M_mismatch")],
        "excluded_auxiliary_not_candidates": excluded_aux,
        "orthogonal_exact_cross_checks": cross_checks,
        "table": table,
    }
    print(json.dumps(result, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
