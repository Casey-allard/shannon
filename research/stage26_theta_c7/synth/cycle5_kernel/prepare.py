"""Build three cycle-3 side books as physical edits of the two frozen min-cut codes."""
import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import re


BASE='FalsifaiC7.Mixed700'
MOD='Cycle5Books'
HERE=Path(__file__).resolve().parent
HEAD="""open ShannonBounds SimpleGraph ShannonBounds.BaseC7
open FalsifaiC7.Parity FalsifaiC7.PhysicalParity FalsifaiC7.BatchCheck
open Cycle4Factors Cycle5Books
set_option maxRecDepth 1000000
set_option maxHeartbeats 32000000
set_option exponentiation.threshold 50000
"""


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ints(data):
    return json.dumps(data)


def numeral(row):
    return sum(v*92**i for i,v in enumerate(row))


def times(rows, hist):
    j=q=0
    for row in rows:
        hs=[hist[v] for v in row]
        mass=math.prod(sum(h) for h in hs)
        u=math.prod(sum(h[1:]) for h in hs)
        v=math.prod(h[1]+h[2] for h in hs)
        s=math.prod(h[1]-h[2] for h in hs)
        j+=mass; q+=mass-u+(v-s)//2
    return j,q


def put(dest, name, ns, imports, body):
    src=''.join('import '+m+'\n' for m in imports)+'\nnamespace '+ns+'\n'+HEAD+'\n'+body+'\nend '+ns+'\n'
    (dest/(name+'.lean')).write_text(src)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for a in ('frozen','ahmed','sparks','packets','output'):
        parser.add_argument(a,type=Path)
    a=parser.parse_args()
    oldgen=HERE.parent/'kernel700/prepare_role_extension.py'
    spec=importlib.util.spec_from_file_location('role_base',oldgen)
    upstream=importlib.util.module_from_spec(spec);spec.loader.exec_module(upstream)
    old=upstream.load(a.frozen.parent/'updates/stage26-mixed/certificate.json',upstream.BASE_CERT)
    seed=upstream.load(a.ahmed/'data/improved-books.json',upstream.AHMED)
    spark=upstream.load(a.sparks/'updates/2026-12-07/certificate.json',upstream.SPARKS)
    physical=upstream.load(a.packets/'cycle3_physical_extension.json','0dd5628da1ec5f4ac89b56d097357b1f78fcaa98b9ab2393c4b024924e6f63c3')
    role=upstream.load(a.packets/'cycle3_role_masks.json',physical['roleMasksSHA256'])
    append=upstream.load(a.packets/'cycle3_appended_rows.json','c1c8b8f9f3049302a426983987f51de9378aa8459fbf6a77b85dab414e5ffe1b')
    done=json.loads((HERE.parent/'cycle4_kernel/side_books_report.json').read_text())
    data=done['finite_data']
    books,requests=upstream.select_books(seed,spark,old,role)
    bank=list(map(frozenset,seed['factors'][:8]+old['factors']))+[frozenset(f) for f in data['extraFactorPoints']]
    hdata=(a.frozen/'FalsifaiC7/Mixed700/SideNumericData.lean').read_text()
    hist=[tuple(map(int,t.split(','))) for t in re.findall('⟨([0-9, ]+)⟩',hdata)]+data['extraHist']
    assert len(hist)==len(bank)==92
    edit=physical['books'][0]['edits'][0]
    original=tuple(bank.index(frozenset(seed['factors'][v])) for v in seed['books']['9'][edit['sourceRow']])
    expanded=list(original)
    expanded[edit['slot']]=bank.index(frozenset(edit['newPoints']))
    assert expanded[edit['slot']]==88 and len(bank[original[edit['slot']]])==26
    dest=a.output/'lean'/MOD;dest.mkdir(parents=True,exist_ok=True)
    for f in ['Patch','Counts']:
        (dest/(f+'.lean')).write_text((HERE/(f+'.lean')).read_text())
    report=[]
    selected=[('Role7A',7,(7,33,0,0),'H[7, 33, 0, 0]'), ('Shared9',9,None,'shared9'),
              ('Role9',9,(9,155,15,0),'H[9, 155, 15, 0]')]
    for name,k,rolekey,title in selected:
        ns=MOD+'.'+name
        prior=BASE+f'.Side{k}Code'
        src=(a.frozen/f'FalsifaiC7/Mixed700/Side{k}CodeData.lean').read_text()
        zs=json.loads(re.search(r'def raw : Array Nat := #(\[[0-9, ]+\])',src).group(1))
        original_rows=[tuple(z//88**i%88 for i in range(k)) for z in zs]
        oldset=set(original_rows)
        assert len(oldset)==len(zs) and oldset==set(map(tuple,old['rows'][str(k)]))
        after=set(map(tuple,books[requests[rolekey]]['rows'])) if rolekey else set(oldset)
        if k==9:
            after.remove(original)
            after.add(tuple(expanded))
        added_row=tuple(bank.index(frozenset(f)) for f in append['books'][title]['row'])
        assert added_row not in after
        after.add(added_row)
        ids=[i for i,r in enumerate(original_rows) if r not in after]
        deleted=[original_rows[i] for i in ids]; added=sorted(after-oldset)
        rs1,rs2=[list(map(numeral,rows)) for rows in (deleted,added)]
        m=len(zs)
        oJ,oQ=map(int,old['sideCounts'][str(k)]);dJ,dQ=times(deleted,hist);aJ,aQ=times(added,hist)
        endJ,endQ=oJ-dJ+aJ,oQ-dQ+aQ
        assert times(after,hist)==(endJ,endQ)
        report.append(dict(name=name,width=k,incumbentRows=m,removed=len(ids),added=len(added),J=str(endJ),Q=str(endQ)))
        inf=f'''def ids : List (Fin {m}) := {ints(ids)}
def removals : List Nat := {ints(rs1)}
def additions : List Nat := {ints(rs2)}
abbrev rows := {prior}.rowsVector
abbrev labels := {prior}.labelBits
abbrev O := oldSet rows labels {prior}.allCovered
abbrev D := dropped rows ids
'''
        put(dest,name+'Data',ns,[MOD+'.Counts',BASE+f'.Side{k}Physical'],inf)
        for key,rs,pair in [('removals',rs1,(dJ,dQ)),('additions',rs2,(aJ,aQ))]:
            tag=name+key.title()
            body=f'''theorem {key}Good : good {k} {key} = true := by decide +kernel
theorem {key}J : ({key}.map (weight {k})).sum = {pair[0]} := by decide +kernel
theorem {key}Q : ({key}.map (avoid {k-1})).sum = {pair[1]} := by decide +kernel
'''
            put(dest,tag,ns,[MOD+'.'+name+'Data'],body)
        bind=f'''theorem indexRows :
    ids.map (fun i : Fin {m} => fun c : Fin {k} => ((rows[i.val]) c).castAdd 4) =
    removals.map (readRow {k}) := by
  simp only [rows, {prior}.rowsVector, Vector.getElem_ofFn]
  decide +kernel
'''
        put(dest,name+'Indices',ns,[MOD+'.'+name+'Data'],bind)
        # Each leaf covers a few rows and can compile independently. The Lean
        # assembler below combines them by list membership, checking every row.
        imports=[]
        group_size=5 if name=='Role9' else 1
        for start in range(0,len(rs2),group_size):
            mod=name+'Mask'+str(start)
            lemmas=[]
            for j,z in enumerate(rs2[start:start+group_size],start):
                lemmas.append(f'''theorem mask{j} : possible {m} labels (readRow {k} {z}) &&& dropBits ids =
    possible {m} labels (readRow {k} {z}) := by decide +kernel
''')
            put(dest,mod,ns,[MOD+'.'+name+'Data'],'\n'.join(lemmas))
            imports.append(MOD+'.'+mod)
        cons='\n'.join(f'  · exact mask{j}' for j in range(len(rs2)))
        body=f'''theorem allMasks : ∀ z ∈ additions, possible {m} labels (readRow {k} z) &&& dropBits ids =
    possible {m} labels (readRow {k} z) := by
  intro z hz
  simp only [additions, List.mem_cons, List.not_mem_nil, or_false] at hz
  rcases hz with {' | '.join(['rfl']*len(rs2))}
{cons}
'''
        put(dest,name+'Masks',ns,imports,body)
        body=f'''abbrev A := pack {k} additions additionsGood
def side := A ∪ (O \\ D)
private theorem hdel : D = pack {k} removals removalsGood := droppedPack rows ids removals removalsGood indexRows
private theorem hdJ : D.card = {dJ} := (congrArg Finset.card hdel).trans ((packCounts {k-1} removals removalsGood).1.trans removalsJ)
private theorem hdQ : (far (strongPower G5 {k}) D (N {k})).card = {dQ} :=
  (congrArg (fun P => (far (strongPower G5 {k}) P (N {k})).card) hdel).trans
    ((packCounts {k-1} removals removalsGood).2.trans removalsQ)
private theorem hA : (strongPower G5 {k}).IsIndepSet ↑A := isIndepSet_codeSet newR (rawCode {k} additions additionsGood)
private theorem hs : Sep (strongPower G5 {k}) A (O \\ D) :=
  sepKept rows labels {prior}.allCovered ids additions additionsGood allMasks
theorem independent : (strongPower G5 {k}).IsIndepSet ↑side :=
  editIndependent O D A {prior}.transformedPhysicalIndependence hA hs
private theorem counts : side.card = {aJ} + ({oJ} - {dJ}) ∧
    (far (strongPower G5 {k}) side (N {k})).card = {aQ} + ({oQ} - {dQ}) :=
  editCounts (G := strongPower G5 {k}) O D A (N {k}) {oJ} {oQ} {dJ} {dQ} {aJ} {aQ}
    (dropSubset rows labels {prior}.allCovered ids) hs {prior}.transformedPhysicalSize {prior}.physicalQ
    hdJ hdQ ((packCounts {k-1} additions additionsGood).1.trans additionsJ)
    ((packCounts {k-1} additions additionsGood).2.trans additionsQ)
theorem size : side.card = {endJ} := counts.1
theorem farSize : (far (strongPower G5 {k}) side (N {k})).card = {endQ} := counts.2
'''
        put(dest,name,ns,[MOD+'.'+name+suffix for suffix in ['Additions','Removals','Indices','Masks']],body)
    put(dest,'Complete',MOD,[MOD+'.'+r['name'] for r in report],'')
    (a.output/'preparation.json').write_text(json.dumps({'module':MOD,'namespace':MOD,'sideBooks':report,
        'roleMaskSHA256':physical['roleMasksSHA256'],'appendedSHA256':sha(a.packets/'cycle3_appended_rows.json')},indent=2)+'\n')
    print(json.dumps(report))


if __name__=='__main__':
    main()
