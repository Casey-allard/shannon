#!/usr/bin/env python3
import sqlite3, sys
con = sqlite3.connect('memory/ARCHIVE_INDEX.sqlite')
q = sys.argv[1]
lim = int(sys.argv[2]) if len(sys.argv) > 2 else 15
rows = con.execute('select c.rel_path,c.start_line,c.end_line,c.heading,c.content from chunks_fts f join chunks c on c.id=f.rowid where chunks_fts match ? limit ?', (q, lim)).fetchall()
print('QUERY:', q, 'rows:', len(rows))
for p,s,e,h,c in rows:
    print(f'--- {p}:{s}-{e} [{h}]')
    txt = c.replace('\n',' ')[:400]
    print(txt)
