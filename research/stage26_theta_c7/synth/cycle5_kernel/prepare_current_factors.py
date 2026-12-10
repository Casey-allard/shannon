"""Emit concrete Lean geometry for the 18 additional factors used by the cycle-5 champion."""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import sys


HERE=Path(__file__).resolve().parent
STAGE=HERE.parents[1]
MOD='Cycle5Atoms'
HEAD="""open ShannonBounds SimpleGraph ShannonBounds.BaseC7
open FalsifaiC7.Parity FalsifaiC7.FactorReflection FalsifaiC7.HistogramKernel
open FalsifaiC7.FactorMasks (sigma sigma_injective sigma_conf evenBase oddBase)
open FalsifaiC7.BatchCheck FalsifaiC7.FastCheck FalsifaiC7.IndexedScan
set_option maxHeartbeats 16000000
set_option maxRecDepth 1000000
set_option exponentiation.threshold 50000
"""
sys.dont_write_bytecode=True
sp=importlib.util.spec_from_file_location('factor_geometry',HERE.parent/'cycle4_kernel/prepare_factors.py')
geometry=importlib.util.module_from_spec(sp);sp.loader.exec_module(geometry)


def put(dest,name,namespace,imports,body):
    (dest/(name+'.lean')).write_text(''.join('import '+p+'\n' for p in imports)+'\nnamespace '+namespace+'\n'+HEAD+'\n'+'\n'.join(body)+'\nend '+namespace+'\n')


def vec(rows):
    return '#v['+',\n  '.join('#v'+str(r) for r in rows)+']'


def masks_literal(ms):
    def one(m): return '('+str(bool(m&1)).lower()+', '+str(bool(m&2)).lower()+')'
    return '['+', '.join(one(m) for m in ms)+']'


def vector_summary(masks):
    counts=Counter(masks)
    return [counts[i] for i in range(4)]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ('frozen','ahmed','inventory','output'):
        parser.add_argument(n,type=Path)
    a=parser.parse_args()
    destination=a.output/'lean'/MOD
    destination.mkdir(parents=True,exist_ok=True)
    data=json.loads(a.inventory.read_text())
    assert data['inputs']['joint_physical.json']=='435bda9fa308a84be036fb365ce34d2c0d14565a781fa90f327d68348557ca92'
    sets=[frozenset(f) for f in data['cycle5NewFactorPoints']]
    assert len(sets)==len(set(sets))==18
    ahmed=geometry.read(a.ahmed/'data/improved-books.json','e431c24180b686c67d6ef218597ed5525a0fe7e92059c49122d92f016f4ecb95')
    frozen=geometry.read(a.frozen.parent/'updates/stage26-mixed/certificate.json','f15a0117f7aad7d1ba7f6c5707fae6c64ebf24755048eaaa12166e19b3d81ca2')
    old=list(map(frozenset,ahmed['factors'][:8]+frozen['factors']+json.loads((HERE.parent/'cycle4_kernel/side_books_report.json').read_text())['finite_data']['extraFactorPoints']))
    assert len(old)==92 and set(sets).isdisjoint(old)
    even,odd=geometry.neighborhood(old[1]),geometry.neighborhood(old[2]|old[3])
    phys=[sorted(f) for f in sets]
    masks=[[int(geometry.transform(x) in even)+2*int(geometry.transform(x) in odd) for x in p] for p in phys]
    stats=list(map(vector_summary,masks))
    put(destination,'Data',MOD,['Cycle4Factors.Physical','FalsifaiC7.Mixed700.HistogramBridge',
        'FalsifaiC7.Mixed700.CrossBridge','FalsifaiC7.IndexedScan'],[
        'def points : Fin 18 → List BaseC7.Code := !['+',\n  '.join(str(p) for p in phys)+']',
        'def P (i : Fin 18) : Finset BaseC7.Code := (points i).toFinset',
        'def size : Fin 18 → Nat := !'+str(list(map(len,phys))),
        'def histogram : Fin 18 → Counts := !['+', '.join('⟨'+', '.join(map(str,h))+'⟩' for h in stats)+']'])
    for i,(pts,ms) in enumerate(zip(phys,masks,strict=True)):
        labels=[[sum(1<<j for j,x in enumerate(pts) if (x//7**c)%7==v) for v in range(7)] for c in range(5)]
        cs=[[items[(v-1)%7]|items[v]|items[(v+1)%7] for v in range(7)] for items in labels]
        body=[f'abbrev pts := points {i}', 'def labels : Vector (Vector Nat 7) 5 := '+vec(labels),
              'def columns : Vector (Vector Nat 7) 5 := '+vec(cs),
              'theorem columnsEq : columnsFromLabels sep7 labels = columns := by decide +kernel',
              'theorem nodup : pts.Nodup := by decide +kernel',
              f'def fastPoint (j : Nat) (x : BaseC7.Code) := wordCheck {len(pts)} labels columns j (codeDigits x)']
        chunks=list(range(0,len(pts),24))
        for g,start in enumerate(chunks):
            v=pts[start:start+24]; m=ms[start:start+24]
            body+=[f'def chunk{g} : List BaseC7.Code := {v}',
                   f'private theorem check{g} : scan fastPoint {start} chunk{g} = true := by decide +kernel',
                   f'private theorem histChunk{g} : (chunk{g}.map (fun z => histogramMask (sigma z))) = {masks_literal(m)} := by decide +kernel']
        last=len(chunks)-1;aggregate=f'chunk{last}';proof=f'check{last}'
        for g in range(last-1,-1,-1):
            body+=[f'private theorem join{g} : scan fastPoint {chunks[g]} (chunk{g} ++ {aggregate}) = true :=',
                   f'  joinScan fastPoint {chunks[g]} {chunks[g+1]} _ _ (by decide +kernel) check{g} {proof}']
            aggregate=f'(chunk{g} ++ {aggregate})';proof=f'join{g}'
        body+=['theorem cover : RangeOK sep7 (rowsOfCodes pts) labels 0 pts.length := by',
               '  refine rangeFromScan sep7 (rowsOfCodes pts) labels pts codeDigits rfl ?_ ?_',
               '  · intro j; simp only [rowsOfCodes, Vector.getElem_ofFn]',
               '  · rw [columnsEq]',f'    exact {proof}',
               f'theorem independent : G5.IsIndepSet ↑(P {i}) := by',
               '  intro x hx y hy hne hadj',
               '  have h := pairwiseOK_forall (independentFromRange nodup labels cover) x (List.mem_toFinset.mp hx) y (List.mem_toFinset.mp hy) hne',
               '  exact Bool.false_ne_true (h.symm.trans hadj.2)',
               f'theorem card : (P {i}).card = size {i} := by',
               '  rw [P, List.toFinset_card_of_nodup nodup]','  rfl',
               f'theorem hist (m : Mask) : profile ((P {i}).image sigma) (graphMask G5 evenBase oddBase) m = (histogram {i}).get m := by',
               f'  rw [P, FalsifaiC7.Mixed700.profileFromList (points {i}) nodup]',
               f'  have hp : points {i} = {aggregate} := by rfl','  rw [hp]',
               '  simp only [List.map_append, '+', '.join('histChunk'+str(g) for g in range(len(chunks)))+']',
               '  rcases m with ⟨a,b⟩','  cases a <;> cases b <;> decide +kernel']
        put(destination,'Factor'+str(i),MOD+'.F'+str(i),[MOD+'.Data'],body)
    body=[]
    for theorem,stmt,leaf,tail in [('independent','G5.IsIndepSet ↑(P i)','independent',''),('card','(P i).card = size i','card',''),('hist','∀ m : Mask, profile ((P i).image sigma) (graphMask G5 evenBase oddBase) m = (histogram i).get m','hist','')]:
        body += [f'theorem {theorem} (i : Fin 18) : {stmt} := by','  fin_cases i']+[
                 f'  · exact F{j}.{leaf}{tail}' for j in range(18)]+[f'#print axioms {theorem}']
    put(destination,'All',MOD,[MOD+'.Factor'+str(i) for i in range(18)],body)
    a.output.joinpath('preparation.json').write_text(json.dumps({'module':MOD,'namespace':MOD,
        'target':'Cycle5Atoms.All','input':data['inputs'],'root':data['cycle5Root'],
        'sizes':list(map(len,phys)),'histograms':stats},indent=2)+'\n')


if __name__=='__main__':
    main()
