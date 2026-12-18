"""Generate the concrete 92-label factor extension over the frozen Mixed700 proof."""
import argparse
from collections import Counter
import hashlib
from itertools import product
import json
import re
from pathlib import Path


BASE = 'FalsifaiC7.Mixed700'
NAMESPACE = 'Cycle4Factors'
OPTIONS = ['open ShannonBounds SimpleGraph ShannonBounds.BaseC7',
           'open FalsifaiC7.Parity FalsifaiC7.HistogramKernel FalsifaiC7.FactorReflection',
           'open FalsifaiC7.FactorMasks (sigma sigma_injective sigma_conf evenBase oddBase)',
           'set_option maxRecDepth 1000000', 'set_option maxHeartbeats 64000000',
           'set_option synthInstance.maxSize 8000']


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read(path, expected):
    raw = path.read_bytes()
    if digest(raw) != expected:
        raise ValueError(f'Unexpected input {path}')
    return json.loads(raw)


def neighborhood(points):
    result = set()
    for point in points:
        digits = [(point // 7**i) % 7 for i in range(5)]
        for digits2 in product(*[[(v-1) % 7, v, (v+1) % 7] for v in digits]):
            result.add(sum(v * 7**i for i, v in enumerate(digits2)))
    return result


def transform(x):
    a, b, c, d, e = [x // 7**i % 7 for i in range(5)]
    return a + 7*((9-c) % 7) + 49*e + 343*b + 2401*((9-d) % 7)


def bitmask(row):
    return sum(1 << i for i, value in enumerate(row) if value)


def write_module(dest, name, imports, body):
    lines = ['import '+item for item in imports] + ['', 'namespace '+NAMESPACE] + OPTIONS
    (dest/(name+'.lean')).write_text('\n'.join(lines + [''] + body + ['', 'end '+NAMESPACE, '']))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('frozen', type=Path, help='generated mincut-proof/formalization directory')
    parser.add_argument('ahmed', type=Path)
    parser.add_argument('packet_dir', type=Path, help='primal/mixed700 directory')
    parser.add_argument('output', type=Path)
    a=parser.parse_args()
    books=read(a.ahmed/'data/improved-books.json', 'e431c24180b686c67d6ef218597ed5525a0fe7e92059c49122d92f016f4ecb95')
    mincut=read(a.frozen.parent/'updates/stage26-mixed/certificate.json','f15a0117f7aad7d1ba7f6c5707fae6c64ebf24755048eaaa12166e19b3d81ca2')
    extension_path = a.packet_dir/'cycle3_physical_extension.json'
    extension=read(extension_path,'0dd5628da1ec5f4ac89b56d097357b1f78fcaa98b9ab2393c4b024924e6f63c3')
    append_path = a.packet_dir/'cycle3_appended_rows.json'
    appended=read(append_path, 'c1c8b8f9f3049302a426983987f51de9378aa8459fbf6a77b85dab414e5ffe1b')
    assert appended['baselineSHA256']==digest(extension_path.read_bytes())
    old=[frozenset(x) for x in books['factors'][:8] + mincut['factors']]
    edit=extension['books'][0]['edits'][0]
    extra=[frozenset(edit['oldPoints']+edit['add'])]
    assert len(extra[0]) == 45 and all(b['edits'][0]['afterFactorSHA256']==edit['afterFactorSHA256'] for b in extension['books'])
    for b in appended['books'].values():
        for points in b['row']:
            f=frozenset(points)
            if f not in old and f not in extra:
                extra.append(f)
    assert len(old)==88 and [len(x) for x in extra]==[45,1,15,2]
    nbh = [neighborhood(x) for x in extra]
    oe=[[not bool(halo & f) for f in old] for halo in nbh]
    ee=[[not bool(halo & f) for f in extra] for halo in nbh]
    even,odd = neighborhood(old[1]), neighborhood(old[2]|old[3])
    masks=[[int(transform(x) in even) + 2*int(transform(x) in odd) for x in sorted(f)] for f in extra]
    hist=[[Counter(row)[i] for i in range(4)] for row in masks]
    out=a.output/'lean'/NAMESPACE;out.mkdir(parents=True,exist_ok=True)
    write_module(out,'Data',[BASE+'.Physical',BASE+'.HistogramBridge',BASE+'.CrossBridge'],[
        'def points : Fin 4 → List Code := !['+',\n  '.join(str(sorted(f)) for f in extra)+']',
        'def extraSet (i : Fin 4) : Finset Code := (points i).toFinset',
        'def extraSize : Fin 4 → Nat := !'+str(list(map(len,extra))),
        'def extraHist : Fin 4 → Counts := !['+', '.join('⟨'+', '.join(map(str,h))+'⟩' for h in hist)+']',
        'def oldMask : Fin 4 → Nat := !'+str(list(map(bitmask,oe))),
        'def extraMask : Fin 4 → Nat := !'+str(list(map(bitmask,ee))),
        'def oldEdge (i : Fin 4) (j : Fin 88) : Bool := (oldMask i).testBit j.val',
        'def extraEdge (i j : Fin 4) : Bool := (extraMask i).testBit j.val'])
    for i,row in enumerate(oe):
        ids=[j for j,b in enumerate(row) if b]
        fs=[BASE+f'.Factor{j}' for j in ids]
        body=[f'theorem nodup{i} : (points {i}).Nodup := by decide +kernel',
              f'theorem independent{i} : G5.IsIndepSet ↑(extraSet {i}) := by',
              '  intro x hx y hy hne hadj',
              f'  have h := pairwiseOK_forall (by decide +kernel : pairwiseOK (points {i}) = true)',
              '    x (List.mem_toFinset.mp hx) y (List.mem_toFinset.mp hy) hne',
              '  exact Bool.false_ne_true (h.symm.trans hadj.2)',
              f'theorem size{i} : (extraSet {i}).card = extraSize {i} := by',
              f'  rw [extraSet, List.toFinset_card_of_nodup nodup{i}]', '  rfl',
              f'theorem hist{i} (m : Mask) : profile ((extraSet {i}).image sigma)',
              f'    (graphMask G5 evenBase oddBase) m = (extraHist {i}).get m := by',
              f'  rw [extraSet, {BASE}.profileFromList _ nodup{i}]',
              f'  have h : (points {i}).map (fun x => histogramMask (sigma x)) = ['+
              ', '.join('('+str(bool(m&1)).lower()+','+str(bool(m&2)).lower()+')' for m in masks[i])+'] := by decide +kernel',
              '  rw [h]', '  rcases m with ⟨a,b⟩', '  cases a <;> cases b <;> decide +kernel']
        for j in ids:
            pre=BASE+f'.Factor{j}'
            body.extend([f'private theorem edge{i}_{j} : Sep G5 (extraSet {i}) ({BASE}.factorSet {j}) := by',
                         f'  change Sep G5 (points {i}).toFinset {pre}.pts.toFinset',
                         f'  apply {BASE}.sepOfCheck',
                         f'  apply crossFromMask {pre}.cover',f'  rw [{pre}.columnsEq]', '  decide +kernel'])
        body.extend([f'theorem oldEdges{i} (j : Fin 88) (h : oldEdge {i} j = true) :',
                     f'    Sep G5 (extraSet {i}) ({BASE}.factorSet j) := by','  fin_cases j'])
        for j,b in enumerate(row):
            body.append(f'  · exact edge{i}_{j}' if b else f'  · exact False.elim ((by decide +kernel : ¬ oldEdge {i} {j} = true) h)')
        body.extend([f'theorem extraEdges{i} (j : Fin 4) (h : extraEdge {i} j = true) :',
                     f'    Sep G5 (extraSet {i}) (extraSet j) := by','  fin_cases j'])
        for j,b in enumerate(ee[i]):
            if b:
                body.extend([f'  · apply {BASE}.sepOfCheck (points {i}) (points {j})', '    decide +kernel'])
            else:
                body.append(f'  · exact False.elim ((by decide +kernel : ¬ extraEdge {i} {j} = true) h)')
        write_module(out, f'Extra{i}', [NAMESPACE+'.Data']+fs, body)
    (out/'Assembly.lean').write_text(Path(__file__).with_name('Assembly.lean').read_text())
    # Reuse the source theorem for an arbitrary product word and its parity
    # profile, specializing it to the new table and its four local interfaces.
    physical_source = a.frozen/'FalsifaiC7/Mixed700/Physical.lean'
    assert digest(physical_source.read_bytes()) == '219ad6cc430bd4b09180e0e7252ccfe0ef69a828056adb90c09690de51cdc532'
    src=physical_source.read_text()
    start=src.index('namespace FalsifaiC7.Mixed700.Physical')
    src=src[start:].replace('FalsifaiC7.Mixed700.Physical','Cycle4Factors.Physical')
    src=src.replace('FalsifaiC7.Mixed700.', 'Cycle4Factors.').replace('Mixed700.', 'Cycle4Factors.').replace('Fin 88','Fin 92')
    first=src.index('theorem numericSizes ');last=src.index('theorem transformedSize ',first)
    src=src[:first]+src[last:]
    src=src.replace('Cycle4Factors.allSizes, numericSizes','Cycle4Factors.allSizes')
    term='exact (histMatches _ _).trans (congrArg (fun c : Counts => c.get m) (numericHist _))'
    assert src.count(term)==1
    src=src.replace(term,'exact histMatches _ _').replace('#print axioms numericSizes\n','').replace('#print axioms numericHist\n','')
    (out/'Physical.lean').write_text('import Cycle4Factors.Assembly\n\n'+src)
    bank=old+extra
    row_inputs=[]
    body=['open FalsifaiC7.PhysicalParity']
    for name, entry in appended['books'].items():
        vector=[bank.index(frozenset(points)) for points in entry['row']]
        if any(vector==r['labels'] for r in row_inputs):
            existing=next(r for r in row_inputs if vector==r['labels'])
            assert entry['addProfile']==existing['addProfile']
            existing['books'].append(name)
            continue
        i=len(row_inputs)
        k=entry['width']
        j,q=entry['addProfile']
        row_inputs.append({'books':[name],'labels':vector, 'addProfile':[j,q]})
        body.extend([f'def row{i} : Fin {k} → Fin 92 := !{vector}',
            f'def rect{i} := wordSet Physical.transformedRealisation row{i}',
            f'theorem rectIndependent{i} : (strongPower G5 {k}).IsIndepSet ↑rect{i} :=',
            f'  isIndepSet_wordSet _ row{i}',
            f'theorem rectSize{i} : rect{i}.card = {j} := by',
            '  rw [rect'+str(i)+', card_wordSet]',
            '  simp only [Realisation.w, Physical.transformedRealisation, Physical.transformedSize]',
            '  decide +kernel',
            f'theorem rectFarSize{i} : (far (strongPower G5 {k}) rect{i}',
            f'    (paritySet evenBase oddBase {k} false)).card = {q} := by',
            f'  rw [rect{i}, Physical.rowFarCard {k-1} row{i}]',
            '  decide +kernel'])
    write_module(out,'Rectangles',[NAMESPACE+'.Physical'],body)
    (out/'Append.lean').write_text(Path(__file__).with_name('Append.lean').read_text())
    (out/'BookCounts.lean').write_text(Path(__file__).with_name('BookCounts.lean').read_text())
    role=json.loads((a.packet_dir/'cycle3_role_masks.json').read_text())
    assert digest((a.packet_dir/'cycle3_role_masks.json').read_bytes())==extension['roleMasksSHA256']
    shareds=[('Shared7',7,0,BASE,BASE,len(mincut['rows']['7']),mincut['sideCounts']['7']),
             ('Shared8',8,1,BASE,BASE,len(mincut['rows']['8']),mincut['sideCounts']['8'])]
    key,counts,masks=next(r for r in role['exceptions'] if r[0]==[7,33,15,0])
    shareds.append(('Role7',7,0,'Stage26RoleSeven.Book0',BASE+'.RoleSeven.Book0',
                    sum(int(mask,16).bit_count() for mask in masks),counts))
    partial_books=[]
    for name,k,idx,mod,namespace,num,counts in shareds:
        module=mod+f'.Side{k}Physical'
        pre=namespace+f'.Side{k}Code'
        j,q=map(int,counts)
        new_j=j+row_inputs[idx]['addProfile'][0]
        partial_books.append({'name':name,'oldRows':num,'J':str(new_j),'Q':str(q)})
        body=['open FalsifaiC7.PhysicalParity',f'namespace {name}',
              f'abbrev oldBook := codeSet {BASE}.Physical.transformedRealisation {pre}.code',
              f'def side := rect{idx} ∪ oldBook',
              f'private theorem noConflict : possible {num} {pre}.labelBits row{idx} = 0 := by decide +kernel',
              f'theorem separated : Sep (strongPower G5 {k}) rect{idx} oldBook :=',
              f'  separatesFromBook row{idx} {pre}.rowsVector {pre}.labelBits {pre}.allCovered',
              f'    {BASE}.SideRelation.sepIrrefl noConflict',
              f'theorem independent : (strongPower G5 {k}).IsIndepSet ↑side :=',
              f'  FalsifaiC7.Gadget.indepUnion rectIndependent{idx} {pre}.transformedPhysicalIndependence separated',
              f'private theorem counts : side.card = {row_inputs[idx]["addProfile"][0]} + {j} ∧',
              f'    (far (strongPower G5 {k}) side (paritySet evenBase oddBase {k} false)).card = {q} :=',
              f'  physicalCounts (G := strongPower G5 {k}) rect{idx} oldBook (paritySet evenBase oddBase {k} false)',
              f'    {row_inputs[idx]["addProfile"][0]} {j} {q} separated rectSize{idx} {pre}.transformedPhysicalSize',
              f'    rectFarSize{idx} {pre}.physicalQ',
              f'theorem size : side.card = {new_j} := counts.1',
              f'theorem farSize : (far (strongPower G5 {k}) side (paritySet evenBase oddBase {k} false)).card = {q} := counts.2',
              f'end {name}']
        write_module(out,'Book'+name,[NAMESPACE+'.BookCounts',module],body)
    write_module(out,'Complete',[NAMESPACE+'.Book'+b['name'] for b in partial_books],[])
    old_table = a.frozen/'FalsifaiC7/Mixed700/FactorTable.lean'
    assert digest(old_table.read_bytes()) == 'b6d2d51a3d2a1c665cf8fff9a094f9d110280ac7ce5fdc978b8bb7c64e95a253'
    literal = re.search(r'def sepMasks : Vector Nat 88 := #v(\[[0-9, ]+\])', old_table.read_text()).group(1)
    old_masks = json.loads(literal)
    assert len(old_masks)==88 and all(0 <= v < (1<<88) for v in old_masks)
    assert all((old_masks[i]>>j)&1 == (old_masks[j]>>i)&1 for i in range(88) for j in range(88))
    assert all(not (old_masks[i]>>i)&1 for i in range(88))
    old_edges=sum(m.bit_count() for m in old_masks)//2
    summary={'sideBooks':partial_books,'rectangles':row_inputs,'extraSizes':list(map(len,extra)),'extraHist':hist,'positiveNewOld':list(map(sum,oe)),
             'positiveNewNewOrdered':sum(map(sum,ee)), 'oldPositiveUndirected':old_edges,
             'appendedPacketSHA256':digest(append_path.read_bytes()), 'sideRelationAlphabet':92,
             'extraFactorPoints':[sorted(f) for f in extra], 'oldEdgeMasks':list(map(bitmask,oe)),
             'extraEdgeMasks':list(map(bitmask,ee))}
    (a.output/'factor-inputs.json').write_text(json.dumps(summary,indent=2)+'\n')
    (a.output/'preparation.json').write_text(json.dumps({'module':NAMESPACE,'namespace':NAMESPACE},indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ('extraFactorPoints','oldEdgeMasks','extraEdgeMasks')}))


if __name__=='__main__':
    main()
