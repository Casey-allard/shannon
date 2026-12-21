#!/usr/bin/env python3
"""Second read-only targeted prior-art search batch for qd-p4-w22 (deep dive on
C7^3 Lasserre/Schrijver, tensor/subrank/slice-rank, exp provenance, and
finite-field fractional Haemers). Writes captured/screening_search2.json/txt."""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

QUERIES = [
    ("F01_c73_schrijver", '"C7^3" AND "Schrijver"', "all"),
    ("F02_c73_lasserre", '"C7^3" AND "Lasserre"', "all"),
    ("F03_c73_las2", '"C7^3" AND "Las"', "all"),
    ("F04_c73_theta", '"C7^3" AND "theta"', "all"),
    ("F05_c73_subrank", '"C7^3" AND "subrank"', "all"),
    ("F06_c73_slice_rank", '"C7^3" AND "slice rank"', "all"),
    ("F07_c73_tensor_rank", '"C7^3" AND "tensor rank"', "all"),
    ("F08_c73_343", '"C7^3" AND "343"', "all"),
    ("F09_las2_343", '"Las_2" AND "343"', "all"),
    ("F10_las2_cube", '"Las_2" AND "cube"', "all"),
    ("F11_las2_c7", '"Las_2" AND "C7"', "all"),
    ("F12_las2plus_c7", '"Las_2^+" AND "C7"', "all"),
    ("F13_vartheta_prime_c7", '"vartheta prime" AND "C7"', "all"),
    ("F14_theta_prime_c7", '"theta prime" AND "C7"', "all"),
    ("F15_theta_prime_cube", '"theta prime" AND "cube"', "all"),
    ("F16_split_closure", '"split closure"', "all"),
    ("F17_variable_split", '"variable-split"', "all"),
    ("F18_vsc_orbital", '"vsc" AND "orbital"', "all"),
    ("F19_nonfitting_subrank", '"non-fitting" AND "subrank"', "all"),
    ("F20_nonfitting_rank", '"non-fitting" AND "rank"', "all"),
    ("F21_border_subrank", '"border subrank"', "all"),
    ("F22_border_subrank_hyphen", '"border-subrank"', "all"),
    ("F23_asymptotic_slice", '"asymptotic slice"', "all"),
    ("F24_zeta_theta", '"zeta^theta"', "all"),
    ("F25_asymmetric", 'asymmetric AND subrank', "all"),
    ("F26_sawin_tao", '"Sawin-Tao"', "all"),
    ("F27_w1_tensor03", '"W1-TENSOR-03"', "all"),
    ("F28_exp129", '"exp129"', "all"),
    ("F29_exp130", '"exp130"', "all"),
    ("F30_exp133", '"exp133"', "all"),
    ("F31_q343", '"Q343" OR "Q_{343}"', "all"),
    ("F32_s35_3", '"T35" AND "343"', "all"),
    ("F33_s32_3", '"S32" AND "3-point"', "all"),
    ("F34_minrk_cube", 'minrk AND "cube"', "all"),
    ("F35_minrk_c73", '"minrk" AND "C7^3"', "all"),
    ("F36_c7cube", '"C7_cube"', "all"),
    ("F37_c7_cube", '"C7_cube" OR "C_7^{\\\\boxtimes 3}"', "all"),
    ("F38_theta_cube_value", '"36.512219" OR "36.512"', "all"),
    ("F39_35_127881", '"35.127881"', "all"),
    ("F40_c7cube_lasserre", '"C7_cube" AND "Lasserre"', "all"),
    ("F41_3point_cube", '"3-point" AND "C7^3"', "all"),
    ("F42_terwilliger_cube", 'Terwilliger AND "C7^3"', "all"),
    ("F43_schrijver_lovasz_hierarchy", '"Lovasz-Schrijver" OR "Lasserre-Schrijver"', "all"),
    ("F44_schrijver_lp_hierarchy", '"Schrijver" AND "LP"', "all"),
    ("F45_positivstellensatz", 'Positivstellensatz', "all"),
    ("F46_subrank_definition", '"subrank" AND "Strassen"', "all"),
    ("F47_asymptotic_spectrum_tensor", '"asymptotic spectrum" AND "tensor"', "all"),
    ("F48_family379", '"Family 379" OR "F379"', "all"),
    ("F49_nonpolystable", 'non-polystable OR nonpolystable', "all"),
    ("F50_degeneration_subrank", '"degeneration" AND "subrank"', "all"),
    ("F51_analytic_rank_refute", '"analytic rank" AND "G3"', "all"),
    ("F52_geometric_rank_c7", '"geometric rank" AND "C7"', "all"),
    ("F53_quantum_functional_c72", '"quantum functional" AND "C7^2"', "all"),
    ("F54_quantum_functional_c7sq", '"quantum functional" AND "C7_sq"', "all"),
    ("F55_Ftheta_c7", '"F_theta" AND "C7"', "all"),
    ("F56_Ftheta_c7sq", '"F_theta" AND "C7_sq"', "all"),
    ("F57_rho_theta_c7", '"rho^theta" AND "C7"', "all"),
    ("F58_vrana_hierarchy", '"Vrana" AND "hierarchy"', "all"),
    ("F59_asymptotic_spectrum_c7", '"asymptotic spectrum" AND "C7"', "all"),
    ("F60_cvz", 'CVZ AND "C7"', "all"),
]

LIKE_SCANS = [
    ("M01_exp168_173", "%exp16%"),
    ("M02_exp129", "%exp129%"),
    ("M03_exp133", "%exp133%"),
    ("M04_theta'_C7", "%vartheta'%C7%"),
    ("M05_zeta_theta", "%zeta^theta%"),
    ("M06_C7cube", "%C_7^{\\boxtimes 3}%"),
    ("M07_36_512", "%36.512%"),
    ("M08_35_127", "%35.127%"),
    ("M09_2058", "%order 2058%"),
    ("M10_D7wrS3", "%D_7 \\wr S_3%"),
]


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
    assert repo is not None
    db = repo / "memory" / "ARCHIVE_INDEX.sqlite"
    con = sqlite3.connect(f"file:{db.as_posix()}?mode=ro&immutable=1", uri=True)
    cur = con.cursor()
    out = {"index_chunks": cur.execute("SELECT COUNT(*) FROM chunks").fetchone()[0],
           "queries": [], "like_scans": []}
    for label, q, kind in QUERIES:
        try:
            rows = cur.execute(
                """SELECT c.rel_path, c.kind, c.start_line, c.end_line, c.heading,
                          snippet(chunks_fts, 3, '[', ']', ' ... ', 40), bm25(chunks_fts)
                   FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid
                   WHERE chunks_fts MATCH ? ORDER BY bm25(chunks_fts) LIMIT 8""",
                [q],
            ).fetchall()
            n = cur.execute(
                """SELECT COUNT(*) FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid
                   WHERE chunks_fts MATCH ?""", [q]).fetchone()[0]
            out["queries"].append({
                "label": label, "query": q, "n_chunks": n, "error": None,
                "hits": [{"rel_path": r[0], "kind": r[1], "start": r[2], "end": r[3],
                          "heading": r[4], "snippet": " ".join((r[5] or "").split())[:360],
                          "bm25": round(float(r[6]), 3)} for r in rows],
            })
        except sqlite3.OperationalError as e:
            out["queries"].append({"label": label, "query": q, "n_chunks": None,
                                   "hits": [], "error": str(e)})
    for label, pat in LIKE_SCANS:
        rows = cur.execute(
            """SELECT rel_path, kind, start_line, end_line, substr(content,1,220)
               FROM chunks WHERE content LIKE ? ORDER BY rel_path, start_line LIMIT 12""",
            [pat]).fetchall()
        n = cur.execute("SELECT COUNT(*) FROM chunks WHERE content LIKE ?", [pat]).fetchone()[0]
        out["like_scans"].append({"label": label, "pattern": pat, "n_chunks": n, "hits": [
            {"rel_path": r[0], "kind": r[1], "start": r[2], "end": r[3],
             "preview": " ".join((r[4] or "").split())[:180]} for r in rows]})
    con.close()
    target = Path(args.out) if args.out else here.parents[1] / "captured"
    target.mkdir(parents=True, exist_ok=True)
    (target / "screening_search2.json").write_text(json.dumps(out, indent=1))
    lines = ["# screening_search2.py report", ""]
    for q in out["queries"]:
        lines.append(f"## {q['label']} MATCH={q['query']!r} n_chunks={q['n_chunks']} err={q['error']}")
        for h in q["hits"]:
            lines.append(f"  - {h['rel_path']}#L{h['start']}-L{h['end']} [{h['kind']}] {h['heading']}")
            lines.append(f"      {h['snippet']}")
        lines.append("")
    for s in out["like_scans"]:
        lines.append(f"## LIKE {s['label']} {s['pattern']!r} n_chunks={s['n_chunks']}")
        for h in s["hits"]:
            lines.append(f"  - {h['rel_path']}#L{h['start']}-L{h['end']} [{h['kind']}] {h['preview']}")
        lines.append("")
    (target / "screening_search2.txt").write_text("\n".join(lines))
    print("wrote", target / "screening_search2.json", "queries", len(QUERIES))
    return 0


if __name__ == "__main__":
    sys.exit(main())
