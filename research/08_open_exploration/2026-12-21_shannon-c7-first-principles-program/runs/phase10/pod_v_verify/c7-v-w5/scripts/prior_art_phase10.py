#!/usr/bin/env python3
"""Phase-10 prior-art / novelty FTS scan for Pod A objects and emerging Phase-10 acronyms.

Queries the repo archive index (memory/ARCHIVE_INDEX.sqlite) read-only.
Also lists phase-1 pod acronyms discovered by a scan (for the record).
"""
from __future__ import annotations

import os
import re
import sqlite3

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(CAMPAIGN)))
DB = os.path.join(REPO, "memory", "ARCHIVE_INDEX.sqlite")

QUERIES = {
    "G_p block Schatten": '"Schatten" AND ("block" OR "representation" OR "fractional")',
    "G_p fractional Schatten": '"fractional Schatten" OR "Schatten spectral-mass"',
    "Schatten p fitting": '"Schatten-p" OR "Schatten p"',
    "H_p Hermitian Schatten": '"Hermitian" AND "Schatten"',
    "Theta_box box secant": '"box-secant" OR "box secant" OR "Theta_box" OR "theta_box"',
    "PSD sign-rank": '"PSD sign-rank" OR "PSD sign rank" OR "r_+"',
    "R_PSD PSD minrank": '"PSD min-rank" OR "PSD minrank" OR "R_PSD"',
    "Phi_op": '"Phi_op" OR "operator-norm closure" OR "semiring"',
    "Q-valuation translate rank": '"Q-valuation" OR "translate rank" OR "translate-rank"',
    "fractional clique cover": '"fractional clique cover" OR "fractional packing"',
    "hypergraph conflict kappa": '"alpha-weighted" OR "conflict hypergraph" OR "kappa"',
    "stable rank surrogate": '"stable rank" OR "effective rank"',
    "orthogonal rank": '"orthogonal representation" OR "orthogonal rank"',
    "TRMI": 'TRMI',
    "EOH": 'EOH',
    "rho2 Lasserre": '"rho_2" OR "rho2" OR "Lasserre-2"',
    "Q-tilde subrank": '"Q~" OR "subrank" OR "asymptotic subrank"',
    "VBP block system": '"versioned block" OR "block system" OR "row-dependent substitution"',
    "weighted-C5 correction": '"weighted pentagon" OR "weighted-C5"',
    "Q_H quotient": '"Q_H" OR "quotient graph" OR "theta-tight block"',
    "umbrella defect": '"umbrella defect" OR "umbrella"',
    "weighted clique cover": '"weighted clique cover" OR "weighted clique"',
    "theta-tight quotient": '"theta-tight" OR "theta tight"',
    "G_p phase10": '"G_p" OR "Schatten-p block"',
    "theta_w": '"theta_w" OR "weighted theta"',
    "rational map Q4": '"rational map" OR "Jacobian" OR "Q4"',
    "TRMI": 'TRMI OR EOH OR "global minimizer"',
}


def main():
    if not os.path.isfile(DB):
        print("archive index missing:", DB)
        return
    con = sqlite3.connect("file:" + DB + "?mode=ro", uri=True)
    cur = con.cursor()
    out_lines = []
    for name, q in QUERIES.items():
        out_lines.append("\n=================== " + name + " ===================")
        out_lines.append("QUERY: " + q)
        try:
            rows = cur.execute(
                """select c.rel_path,c.start_line,c.end_line,c.heading,c.content
                   from chunks_fts join chunks c on c.id=chunks_fts.rowid
                   where chunks_fts match ? order by rank limit 7""", (q,)).fetchall()
        except Exception as e:
            out_lines.append("ERR " + repr(e))
            continue
        for r in rows:
            txt = r[4][:230].replace("\n", " ")
            out_lines.append(f"- {r[0]}:{r[1]}-{r[2]} [{r[3][:60]}] | {txt}")
    # Phase-10 acronym scan
    out_lines.append("\n=================== Phase-10 acronym frequency (runs/phase10) ===================")
    counts = {}
    root = os.path.join(CAMPAIGN, "runs", "phase10")
    for dirpath, _, files in os.walk(root):
        if "c7-v-w5" in dirpath:
            continue
        for fn in files:
            if fn.endswith((".md", ".json", ".py", ".txt")):
                try:
                    txt = open(os.path.join(dirpath, fn), errors="ignore").read()
                except Exception:
                    continue
                for tok in re.findall(r"\b[A-Z][A-Z0-9_~]{2,12}\b", txt):
                    counts[tok] = counts.get(tok, 0) + 1
    out_lines.append(", ".join(f"{k}:{v}" for k, v in sorted(counts.items(), key=lambda kv: -kv[1])[:60]))
    txt = "\n".join(out_lines)
    with open(os.path.join(W5, "outputs", "prior_art_phase10.txt"), "w") as f:
        f.write(txt + "\n")
    print(txt[:6000])
    print("\nwrote outputs/prior_art_phase10.txt")


if __name__ == "__main__":
    main()
