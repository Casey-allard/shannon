#!/usr/bin/env python3
"""Wildcards seat: targeted archive FTS audit (direct SQLite; same INDEX as README)."""
import sqlite3, json, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[4]
DB = ROOT / 'memory' / 'ARCHIVE_INDEX.sqlite'
QUERIES = [
    '"split closure"', '"split cut"', '"split rank"', '"lift-and-project"',
    '"theta body" AND "split"', '"disjunctive" AND "stable set"',
    '"asymptotic spectrum distance"', '"asymptotic spectrum of tensors is connected"',
    '"finite blocklength"', '"meta-converse"', '"finite blocklength zero-error"',
    '"sofic entropy"', '"mean dimension"', '"L2 Betti"',
    '"Schur multiplier norm"', '"completely bounded" AND "Schur"',
    '"operator space" AND "independence number"', '"Haagerup"',
    '"Lorentzian" AND "independence polynomial"', '"Chow ring"', '"Bergman fan"',
    '"valuated matroid"', '"matroid Hodge"', '"Terwilliger"',
    '"harmonic analysis" AND "symmetric group"', '"representation stability"',
    '"invariant theory" AND "stable"', '"operad"', '"free probability"',
    '"discrete Ricci"', '"Bakry"', '"Ingleton"', '"linear rank inequalities"',
    '"polynomial method" AND "multiplicity"', '"higher order Fourier"',
]
def main():
    con = sqlite3.connect(str(DB))
    out = []
    for q in QUERIES:
        try:
            n = con.execute('select count(*) from chunks_fts where chunks_fts match ?', (q,)).fetchone()[0]
            rows = con.execute('select c.rel_path,c.start_line,c.end_line from chunks_fts f join chunks c on c.id=f.rowid where chunks_fts match ? limit 4', (q,)).fetchall()
            out.append({'q': q, 'hits': int(n), 'sample': [f'{r[0]}:{r[1]}-{r[2]}' for r in rows]})
        except Exception as e:
            out.append({'q': q, 'error': str(e)})
    dest = pathlib.Path(__file__).with_name('fts_audit.json')
    dest.write_text(json.dumps(out, indent=1))
    for r in out:
        print(f"{r.get('hits','ERR'):>4}  {r['q']}  {r.get('error','')}")
        for s in r.get('sample', [])[:2]: print('        ', s)
if __name__ == '__main__': main()
