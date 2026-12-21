#!/usr/bin/env python3
"""Batch read-only prior-art searches for the Pod-4 screening ledger (qd-p4-w22).

Runs labeled FTS5 MATCH queries and LIKE scans against the existing archive index
snapshot (memory/ARCHIVE_INDEX.sqlite) in immutable read-only mode. Writes
JSON + a compact text report. Diagnostic recall only.

Usage: python3 -B screening_search.py [--out DIR]
"""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

QUERIES = [
    # --- A. fractional Haemers over F_p and k>=3 ---
    ("A01_fractional_haemers", '"fractional Haemers"', "all"),
    ("A02_haemers_characteristic", '"Haemers" AND "characteristic"', "all"),
    ("A03_haemers_finite_field", '"Haemers" AND "finite field"', "all"),
    ("A04_haemers_kblock", '"Haemers" AND "block"', "all"),
    ("A05_haemers_odd_cycle", '"Haemers" AND "odd cycle"', "all"),
    ("A06_haemers_all_fields", '"Haemers" AND "all fields"', "all"),
    ("A07_haemers_minrank", 'haemers AND minrank', "all"),
    ("A08_bukh_cox", 'Bukh AND Cox', "all"),
    ("A09_haemers_tensor", '"Haemers" AND "tensor"', "all"),
    ("A10_haemers_asymptotic", '"Haemers" AND "asymptotic"', "all"),
    ("A11_haemers_submodular", '"Haemers" AND "submodular"', "all"),
    ("A12_haemers_blowup", '"Haemers" AND "blowup"', "all"),
    ("A13_haemers_C7_squared", '"Haemers" AND "C7"', "all"),
    ("A14_minrank_C7", 'minrank AND "C7"', "all"),
    ("A15_haemers_f2_f3", '"Haemers" AND "F_2"', "all"),
    ("A16_haemers_fp", '"Haemers" AND "F_p"', "all"),
    ("A17_haemers_rank", '"Haemers" AND "minrank"', "all"),

    # --- B. quantum functionals / Vrana-Zuiddam / asymptotic spectrum ---
    ("B01_quantum_functional", '"quantum functional"', "all"),
    ("B02_vrana_zuiddam", 'Vrana AND Zuiddam', "all"),
    ("B03_zuiddam", 'Zuiddam', "all"),
    ("B04_vrana", 'Vrana', "all"),
    ("B05_asymptotic_spectrum", '"asymptotic spectrum"', "all"),
    ("B06_asymptotic_spectrum_graph", '"asymptotic spectrum" AND "graph"', "all"),
    ("B07_strassen_asymptotic", 'Strassen AND "asymptotic"', "all"),
    ("B08_strassen_quantum", 'Strassen AND "quantum"', "all"),
    ("B09_quantum_graph_parameter", '"quantum graph"', "all"),
    ("B10_quantum_independence", '"quantum independence"', "all"),
    ("B11_vrana_homomorphism", '"Vrana" AND "homomorphism"', "all"),
    ("B12_asymptotic_spectrum_upper", '"asymptotic spectrum" AND "upper"', "all"),
    ("B13_spectral_point_cone", '"spectral point"', "all"),
    ("B14_theta_quantum_functional", '"theta" AND "quantum functional"', "all"),
    ("B15_entanglement_assisted_capacity", '"entanglement-assisted" AND "capacity"', "doc"),
    ("B16_quantum_functional_C7", '"quantum functional" AND "C7"', "all"),

    # --- C. Schrijver theta' / Lasserre / hierarchy on C7^3 ---
    ("C01_schrijver_theta", '"Schrijver" AND "theta"', "all"),
    ("C02_schrijver_vartheta", '"Schrijver" AND "vartheta"', "all"),
    ("C03_schrijver_theta_prime", '"Schrijver" AND "theta prime"', "all"),
    ("C04_szegedy", 'Szegedy AND "theta"', "all"),
    ("C05_lasserre_C7", 'Lasserre AND "C7"', "all"),
    ("C06_lasserre_odd_cycle", 'Lasserre AND "odd cycle"', "all"),
    ("C07_lasserre_shannon", 'Lasserre AND "Shannon"', "all"),
    ("C08_lasserre_independence", 'Lasserre AND "independence"', "all"),
    ("C09_schrijver_hierarchy", '"Schrijver" AND "hierarchy"', "all"),
    ("C10_npa_C7", 'NPA AND "C7"', "all"),
    ("C11_npa_level", 'NPA AND "level"', "all"),
    ("C12_npa_degree", 'NPA AND "degree"', "all"),
    ("C13_terwilliger", 'Terwilliger', "all"),
    ("C14_higher_order_lasserre", '"higher-order" AND "Lasserre"', "all"),
    ("C15_vartheta3", 'vartheta AND "3-point"', "all"),
    ("C16_c7_cubed", '"C7^3"', "all"),
    ("C17_c7_box3", '"C_7^{\\boxtimes 3}"', "all"),
    ("C18_343_vertices", '"343 vertices"', "all"),
    ("C19_d7_wr_s3", '"D7 wr S3"', "all"),
    ("C20_symmetry_reduced_lasserre", '"symmetry-reduced" AND "Lasserre"', "all"),
    ("C21_lasserre_sdp", 'Lasserre AND "SDP"', "all"),
    ("C22_schrijver_sdp_c7", '"Schrijver" AND "C7"', "all"),

    # --- D. tensor rank / asymmetric subrank / slice rank on C7^3 ---
    ("D01_subrank", 'subrank', "all"),
    ("D02_asymptotic_subrank", '"asymptotic subrank"', "all"),
    ("D03_asymmetric_subrank", '"asymmetric subrank"', "all"),
    ("D04_slice_rank_C7", '"slice rank" AND "C7"', "all"),
    ("D05_slice_rank_odd_cycle", '"slice rank" AND "odd cycle"', "all"),
    ("D06_slice_rank_shannon", '"slice rank" AND "Shannon"', "all"),
    ("D07_tensor_rank_shannon", '"tensor rank" AND "Shannon"', "all"),
    ("D08_tensor_rank_C7", '"tensor rank" AND "C7"', "all"),
    ("D09_strassen_subrank", 'Strassen AND subrank', "all"),
    ("D10_support_functional", '"support functional"', "all"),
    ("D11_partition_rank", '"partition rank"', "all"),
    ("D12_clp_slice", 'CLP AND slice', "all"),
    ("D13_single_copy_clp", '"single-copy" AND "CLP"', "all"),
    ("D14_geometric_rank", '"geometric rank"', "all"),
    ("D15_analytic_rank", '"analytic rank"', "all"),
    ("D16_c7_cubed_tensor", 'tensor AND "C7" AND "cube"', "all"),
    ("D17_tensor_rank_odd", '"tensor rank" AND "odd"', "all"),
    ("D18_slice_rank_cycle", '"slice rank" AND "cycle"', "all"),
    ("D19_asymptotic_tensor", '"asymptotic" AND "subrank"', "all"),
    ("D20_cap_set_slice", '"cap set" AND "slice rank"', "all"),
    ("D21_quantum_functional_tensor", '"quantum functional" AND "tensor"', "all"),
    ("D22_tensor_rank_lower", '"tensor rank" AND "lower bound"', "all"),

    # --- E. other relevant closed engines / quantum hierarchy ---
    ("E01_npa_hierarchy", '"NPA hierarchy"', "all"),
    ("E02_theta_body", '"theta body"', "all"),
    ("E03_schrijver_theta_odd_cycle", '"Schrijver" AND "odd"', "all"),
    ("E04_lovasz_theta_C7_exact", '"Lovasz theta" AND "C7"', "all"),
    ("E05_lasserre_moment", 'Lasserre AND "moment"', "all"),
    ("E06_free_spectrahedron", '"free spectrahedron"', "all"),
    ("E07_tsirelson", 'Tsirelson', "all"),
    ("E08_quantum_homomorphism", '"quantum homomorphism"', "all"),
    ("E09_noncommutative_theta", 'noncommutative AND theta', "all"),
    ("E10_theta_plus", '"theta+" OR "theta^+"', "all"),
]

LIKE_SCANS = [
    ("L01_exp168", "%exp168%"),
    ("L02_exp169", "%exp169%"),
    ("L03_exp170", "%exp170%"),
    ("L04_exp171", "%exp171%"),
    ("L05_exp172", "%exp172%"),
    ("L06_exp173", "%exp173%"),
    ("L07_exp143_145", "%exp143%"),
    ("L08_exp134_142", "%exp134%"),
    ("L09_c7_cubed_box", "%C_7^{\\boxtimes 3}%"),
    ("L10_C7_sq_cubed", "%C7^{\\boxtimes 3}%"),
    ("L11_2058", "%2058%"),
    ("L12_343vertices", "%343 vertices%"),
    ("L13_quantum_functional", "%quantum functional%"),
    ("L14_vrana_zuiddam", "%Zuiddam%"),
    ("L15_schrijver_theta", "%Schrijver%"),
]

# All distinct experiment numbers expNNN mentioned in the indexed chunks.
EXP_SQL = r"""
SELECT c.rel_path, c.start_line, c.content FROM chunks c
WHERE c.content LIKE '%exp%' AND c.kind IN ('doc','lean','tex','code')
"""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    here = Path(__file__).resolve()
    repo = None
    for p in [here, *here.parents]:
        if (p / "memory" / "ARCHIVE_INDEX.sqlite").exists():
            repo = p
            break
    if repo is None:
        raise SystemExit("repo root not found")
    db = repo / "memory" / "ARCHIVE_INDEX.sqlite"
    con = sqlite3.connect(f"file:{db.as_posix()}?mode=ro&immutable=1", uri=True)
    cur = con.cursor()
    meta = cur.execute("SELECT COUNT(*) FROM chunks").fetchone()[0]
    out = {"index_chunks": meta, "queries": [], "like_scans": [], "exp_scan": {}}
    for label, q, kind in QUERIES:
        extra, params = "", []
        if kind != "all":
            extra = " AND c.kind = ?"
            params.append(kind)
        try:
            rows = cur.execute(
                f"""SELECT c.rel_path, c.kind, c.start_line, c.end_line, c.heading,
                           snippet(chunks_fts, 3, '[', ']', ' ... ', 40), bm25(chunks_fts)
                    FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid
                    WHERE chunks_fts MATCH ? {extra}
                    ORDER BY bm25(chunks_fts) LIMIT 8""",
                [q, *params],
            ).fetchall()
            n = cur.execute(
                f"""SELECT COUNT(*) FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid
                    WHERE chunks_fts MATCH ? {extra}""",
                [q, *params],
            ).fetchone()[0]
            hits = [
                {"rel_path": r[0], "kind": r[1], "start": r[2], "end": r[3],
                 "heading": r[4], "snippet": " ".join((r[5] or "").split())[:360],
                 "bm25": round(float(r[6]), 3)}
                for r in rows
            ]
            out["queries"].append({"label": label, "query": q, "kind": kind,
                                   "n_chunks": n, "hits": hits, "error": None})
        except sqlite3.OperationalError as e:
            out["queries"].append({"label": label, "query": q, "kind": kind,
                                   "n_chunks": None, "hits": [], "error": str(e)})
    for label, pat in LIKE_SCANS:
        rows = cur.execute(
            """SELECT c.rel_path, c.kind, c.start_line, c.end_line,
                      substr(c.content,1,240)
               FROM chunks c WHERE c.content LIKE ? ORDER BY c.rel_path, c.start_line LIMIT 12""",
            [pat],
        ).fetchall()
        n = cur.execute("SELECT COUNT(*) FROM chunks WHERE content LIKE ?", [pat]).fetchone()[0]
        out["like_scans"].append({
            "label": label, "pattern": pat, "n_chunks": n,
            "hits": [{"rel_path": r[0], "kind": r[1], "start": r[2], "end": r[3],
                      "preview": " ".join((r[4] or "").split())[:180]} for r in rows],
        })
    # Experiment-number scan: collect every expNNN occurrence with file and line.
    import re
    expmap = {}
    seen = set()
    for rel, sl, content in cur.execute(EXP_SQL):
        for m in re.finditer(r"\bexp(\d{1,3})\b", content or ""):
            num = int(m.group(1))
            if num < 60:
                continue
            key = (rel, sl, num)
            if key in seen:
                continue
            seen.add(key)
            ent = expmap.setdefault(str(num), {"count": 0, "examples": []})
            ent["count"] += 1
            if len(ent["examples"]) < 6:
                ent["examples"].append({"rel_path": rel, "start_line": sl})
    out["exp_scan"] = {
        "numbers_found": sorted(int(k) for k in expmap),
        "max_exp": max((int(k) for k in expmap), default=None),
        "by_number": expmap,
    }
    con.close()
    target = Path(args.out) if args.out else here.parents[1] / "captured"
    target.mkdir(parents=True, exist_ok=True)
    (target / "screening_search.json").write_text(json.dumps(out, indent=1))
    # Compact text report
    lines = [f"# screening_search.py report", f"index_chunks={meta}", ""]
    for q in out["queries"]:
        lines.append(f"## {q['label']}  MATCH={q['query']!r} kind={q['kind']} n_chunks={q['n_chunks']} err={q['error']}")
        for h in q["hits"]:
            lines.append(f"  - {h['rel_path']}#L{h['start']}-L{h['end']} [{h['kind']}] {h['heading']}")
            lines.append(f"      {h['snippet']}")
        lines.append("")
    for s in out["like_scans"]:
        lines.append(f"## LIKE {s['label']} {s['pattern']!r} n_chunks={s['n_chunks']}")
        for h in s["hits"]:
            lines.append(f"  - {h['rel_path']}#L{h['start']}-L{h['end']} [{h['kind']}] {h['preview']}")
        lines.append("")
    lines.append("## EXP SCAN")
    lines.append(f"numbers_found={out['exp_scan']['numbers_found']}")
    lines.append(f"max_exp={out['exp_scan']['max_exp']}")
    for k in sorted(out["exp_scan"]["by_number"], key=int):
        e = out["exp_scan"]["by_number"][k]
        lines.append(f"  exp{k}: n={e['count']} examples={[x['rel_path'] for x in e['examples']]}")
    (target / "screening_search.txt").write_text("\n".join(lines))
    print(f"wrote {target/'screening_search.json'} and .txt; queries={len(QUERIES)} like={len(LIKE_SCANS)}")
    print("exp numbers:", out["exp_scan"]["numbers_found"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
