"""Emit every positive separation of the 18 new cycle-5 factors against the 110-letter bank."""
import argparse
import json
from pathlib import Path
import sys
sys.dont_write_bytecode=True
from prepare_current_factors import MOD, STAGE, HERE, geometry, put


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ('frozen','ahmed','inventory','output'):
        parser.add_argument(n,type=Path)
    parser.add_argument('--previous-physical-source', type=Path,
        default=STAGE/'scratch/cycle4/kernel/augmented/lean/Cycle4Factors/Physical.lean')
    a=parser.parse_args()
    dest=a.output/'lean'/MOD
    data=json.loads(a.inventory.read_text())
    sets=list(map(frozenset,data['cycle5NewFactorPoints']))
    assert len(sets)==18 and data['inputs']['joint_physical.json']=='435bda9fa308a84be036fb365ce34d2c0d14565a781fa90f327d68348557ca92'
    prev=json.loads((HERE.parent/'cycle4_kernel/side_books_report.json').read_text())['finite_data']
    ahmed=geometry.read(a.ahmed/'data/improved-books.json','e431c24180b686c67d6ef218597ed5525a0fe7e92059c49122d92f016f4ecb95')
    frozen=geometry.read(a.frozen.parent/'updates/stage26-mixed/certificate.json','f15a0117f7aad7d1ba7f6c5707fae6c64ebf24755048eaaa12166e19b3d81ca2')
    old=list(map(frozenset,ahmed['factors'][:8]+frozen['factors']+prev['extraFactorPoints']))
    bank=old+sets
    halo=list(map(geometry.neighborhood,sets))
    masks=[[int(halo[i].isdisjoint(g)) for g in bank] for i in range(len(sets))]
    groups=[('old',0,88,'FalsifaiC7.Mixed700.factorSet'),('four',88,92,'Cycle4Factors.extraSet'),('new',92,110,MOD+'.P')]
    lines=[]
    for lab,lo,hi,_ in groups:
        lines+=['def '+lab+'Mask : Fin 18 → Nat := !'+str([sum(row[j]<<(j-lo) for j in range(lo,hi)) for row in masks]),
                f'def {lab}Edge (i : Fin 18) (j : Fin {hi-lo}) : Bool := ({lab}Mask i).testBit j.val']
    put(dest,'RelationData',MOD,[MOD+'.Data'],lines)
    frozen_ns='FalsifaiC7.Mixed700'
    for i,row in enumerate(masks):
        imports={MOD+'.RelationData',MOD+'.Factor'+str(i)}
        body=[]
        for lab,lo,hi,F in groups:
            for j in range(lo,hi):
                if not row[j]:continue
                t=j-lo
                name=f'{lab}{t}'
                if lo==0:
                    target=frozen_ns+'.Factor'+str(t)
                    imports.add(target)
                    target_pts=target+'.pts'
                elif lo==88:
                    target=None; target_pts=f'(Cycle4Factors.points {t})'
                else:
                    target=MOD+'.F'+str(t)
                    imports.add(MOD+'.Factor'+str(t))
                    target_pts=target+'.pts'
                use_reverse=target is None or len(sets[i])>len(bank[j])
                body += [f'private theorem {name} : Sep G5 ({MOD}.P {i}) ({F} {t}) := by']
                source=MOD+'.F'+str(i)
                if use_reverse:
                    body+=['  apply FalsifaiC7.Mixed700.sepReverse',
                           f'  change Sep G5 {target_pts}.toFinset {source}.pts.toFinset']
                    label=source
                else:
                    body += [f'  change Sep G5 {source}.pts.toFinset {target_pts}.toFinset']
                    label=target
                body+=['  apply FalsifaiC7.Mixed700.sepOfCheck',f'  apply crossFromMask {label}.cover',
                       f'  rw [{label}.columnsEq]','  decide +kernel']
            body+=[f'theorem {lab} (j : Fin {hi-lo}) (h : {lab}Edge {i} j = true) : Sep G5 ({MOD}.P {i}) ({F} j) := by','  fin_cases j']+[
                f'  · exact {lab}{j-lo}' if row[j] else
                f'  · exact False.elim ((by decide +kernel : ¬ {lab}Edge {i} {j-lo} = true) h)' for j in range(lo,hi)]
        put(dest,'Edges'+str(i),MOD+'.E'+str(i),sorted(imports),body)
    body=[]
    for lab,lo,hi,F in groups:
        body+=[f'theorem sound{lab} (i : Fin 18) (j : Fin {hi-lo}) (h : {lab}Edge i j = true) : Sep G5 (P i) ({F} j) := by',
              '  fin_cases i']+[f'  · exact E{i}.{lab} j h' for i in range(len(sets))]
    put(dest,'AllEdges',MOD,[MOD+'.Edges'+str(i) for i in range(18)],body)
    (dest/'Assembly.lean').write_text((HERE/'CurrentAssembly.lean').read_text())
    # Use the released source of the transformed realization and its full side
    # histogram theorems. Only the factor interface and finite alphabet change.
    c4_opts=a.previous_physical_source
    ref=STAGE/'synth/cycle4_kernel/factor_report.json'
    assert geometry.digest(c4_opts.read_bytes()) == json.loads(ref.read_text())['sources_sha256']['Physical.lean']
    src=c4_opts.read_text().replace('import Cycle4Factors.Assembly','import Cycle5Atoms.Assembly')
    src=src.replace('Cycle4Factors.', 'Cycle5Augmented.').replace('Fin 92','Fin 110')
    (dest/'Physical.lean').write_text(src)
    summary={'newToOld':sum(sum(r[:92]) for r in masks),'newToNewUndirected':sum(sum(r[92:]) for r in masks)//2,
             'masks':[str(sum(b<<j for j,b in enumerate(r))) for r in masks]}
    (a.output/'relation-preparation.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':
    main()
