#!/usr/bin/env python3
r"""
Stage 26 Cycle 19 — L-R1 Exporter & Exact Verifier Bridge for 700D Physical Code.
Author: primal-architect (`primal/cycle19_recovery/lr1_export.py`)

Exports the exact Cycle 5 700D physical state (all 10 side books, unique factor point lists,
exact point types (z,e,o,b), and exact terminal gradient ratios dQ/dJ) into scratch/primal_c5_state.txt
for the compiled C++ bit-sliced physical engine (lr1_engine.cpp).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
C5 = ROOT / "primal" / "cycle5_physical"
SCRATCH = ROOT / "scratch"
AHMED = SCRATCH / "primal_refs" / "ahmed"
SPARKS = SCRATCH / "primal_refs" / "sparks"
OUT_TXT = SCRATCH / "primal_c5_state.txt"

sys.path.insert(0, str(C5))
from start import Start, Terminal  # noqa: E402


def main() -> None:
    t0 = time.time()
    base = Start(AHMED, SPARKS)
    pkt = json.loads((C5 / "joint_physical.json").read_text())
    bank = [base.factor(pts) for pts in pkt["factors"]]

    books = {}
    sides = base.side.copy()
    for name in base.selections:
        keys, words = base.rows(name)
        if name in pkt["books"]:
            item = pkt["books"][name]
            gone = {tuple(k) for k in item["retired"]}
            kept = [(k, w) for k, w in zip(keys, words) if k not in gone]
            for idx, raw in enumerate(item["newRows"]):
                kept.append(((5, idx), tuple(bank[i] for i in raw)))
            keys = [k for k, _ in kept]
            words = [w for _, w in kept]
            sides[name] = tuple(item["side"])
        books[name] = (keys, words)

    # Exact point types (0=z, 1=e, 2=o, 3=b) for all 16,807 points of Z_7^5
    pt_hist = base.api.F.mask_histograms(
        {x: (x,) for x in range(16807)},
        base.balls["N"],
        base.balls["A"] | base.balls["D"],
    )
    pt_type = [pt_hist[x].index(1) for x in range(16807)]

    term = Terminal(base)
    M0 = term.mass(sides)
    root0 = base.api.X.checked_floor(M0, 700, 30)

    # Collect only factors actually used across the 10 books
    used_facs = sorted({f for _, words in books.values() for w in words for f in w})
    fac_remap = {f: i for i, f in enumerate(used_facs)}

    book_names = [
        "shared3", "shared4", "shared5", "shared6", "shared7", "shared8",
        "H[7, 33, 0, 0]", "H[7, 33, 15, 0]", "shared9", "H[9, 155, 15, 0]",
    ]

    lines = []
    lines.append(" ".join(str(t) for t in pt_type))
    lines.append(str(len(used_facs)))
    for f in used_facs:
        pts = base.phys[f]
        lines.append(f"{len(pts)} " + " ".join(str(x) for x in pts))
    lines.append(str(len(book_names)))
    for name in book_names:
        _, words = books[name]
        k = len(words[0])
        j0, q0 = sides[name]
        sJ = sides.copy()
        sJ[name] = (j0 + 1, q0)
        sQ = sides.copy()
        sQ[name] = (j0, q0 + 1)
        dJ = term.mass(sJ) - M0
        dQ = term.mass(sQ) - M0
        ratio = dQ / dJ if dJ else 0.0
        # Store book header: name_no_spaces k n_rows ratio
        safe_name = name.replace(" ", "")
        lines.append(f"{safe_name} {k} {len(words)} {ratio:.15e}")
        for w in words:
            lines.append(" ".join(str(fac_remap[f]) for f in w))

    OUT_TXT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Exported {len(book_names)} books ({len(used_facs)} unique factors) to {OUT_TXT} in {time.time()-t0:.2f}s | root0={root0}", flush=True)


if __name__ == "__main__":
    main()
