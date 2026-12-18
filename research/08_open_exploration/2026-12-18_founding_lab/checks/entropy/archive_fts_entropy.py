#!/usr/bin/env python3
"""Direct SQLite FTS5 prior-art queries for the entropy seat (task-2)."""
from pathlib import Path
import sqlite3

ROOT = Path(__file__).resolve().parents[4]
DB = ROOT / 'memory' / 'ARCHIVE_INDEX.sqlite'

QUERIES = [
    '"graph entropy"',
    '"fractional clique cover"',
    '"Körner" OR "Korner"',
    '"entropy power"',
    '"SDPI"',
    '"strong data processing"',
    '"difference entropy"',
    '"Ruzsa" AND "C_7"',
    '"Renyi" AND "graph entropy"',
    '"Rényi" AND "graph entropy"',
    '"relative graph entropy"',
    '"spectral point" AND entropy',
    '"Marton" AND theta',
    '"cube smear" OR "cube-smear"',
    '"disjoint union" AND entropy',
    '"convex corner" AND entropy',
    '"nonlinear SDPI"',
    '"W32.3"',
]

def main() -> None:
    con = sqlite3.connect(DB)
    for q in QUERIES:
        try:
            rows = con.execute(
                'select c.rel_path,c.start_line,c.end_line,c.heading '
                'from chunks_fts f join chunks c on c.id=f.rowid '
                'where chunks_fts match ? order by rank limit 8',
                (q,),
            ).fetchall()
        except Exception as exc:
            print('ERROR', q, exc)
            continue
        print(f'## {q}  [{len(rows)} shown]')
        for rel, start, end, heading in rows:
            print(f'  {rel}:{start}-{end} :: {heading}')
        print()
    con.close()

if __name__ == '__main__':
    main()