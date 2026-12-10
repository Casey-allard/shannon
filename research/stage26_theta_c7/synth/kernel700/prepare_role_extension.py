"""Generate a separately named physical proof extension against a frozen Mixed700 tree."""
import argparse
from collections import defaultdict
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

BASE = 'FalsifaiC7.Mixed700'
BASE_CERT = 'f15a0117f7aad7d1ba7f6c5707fae6c64ebf24755048eaaa12166e19b3d81ca2'
AHMED = 'e431c24180b686c67d6ef218597ed5525a0fe7e92059c49122d92f016f4ecb95'
SPARKS = 'e50245bf8d594265c91cc90c134feca20cec0a47618e0d6f308c0d1d8c73fcf1'


def load(path, digest=None):
    raw = path.read_bytes()
    if digest and hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f'Wrong source hash: {path}')
    return json.loads(raw)


def edit(text, before, after):
    if text.count(before) != 1:
        raise ValueError(f'Unexpected generator version at {before!r}')
    return text.replace(before,after)


def execute(script, path):
    subprocess.run([sys.executable,'-B',script],cwd=path,check=True,stdout=subprocess.DEVNULL)


def select_books(seed, x002, candidate, role):
    # The eight inherited factors use the common BPZ labels. Fill the remaining
    # 80 slots from the frozen physical certificate, regardless of source IDs.
    frozen_bank = seed['factors'][:8] + candidate['factors']
    indexes = {frozenset(points):i for i,points in enumerate(frozen_bank)}
    owners = [(seed['books'],seed['factors']), (x002['rows'],seed['factors'][:8]+x002['factors'])]
    books, requests = {}, {}
    for key,counts,masks in role['exceptions']:
        k,l,r,which = key
        if which not in (0,1) or not 3 <= k <= 9 or len(masks) != 2 or tuple(key) in requests:
            raise ValueError('Invalid exception')
        rows = []
        for (source,bank),mask in zip(owners,masks,strict=True):
            source_rows = source[str(k)]
            bits = int(mask,16)
            if not 0 <= bits < 1<<len(source_rows):
                raise ValueError('Invalid source mask')
            for i,row in enumerate(source_rows):
                if (bits>>i)&1:
                    rows.append(tuple(indexes[frozenset(bank[j])] for j in row))
        ordered = tuple(sorted(rows))
        if ordered not in books:
            books[ordered] = {'id':len(books),'k':k,'counts':list(map(int,counts)), 'rows':rows}
        book = books[ordered]
        if book['counts'] != list(map(int,counts)):
            raise ValueError('One row catalog carries two counts')
        requests[tuple(key)] = book['id']
    return list(books.values()), requests


def patch_recursive(text):
    text = edit(text,'def side_pair(mode):','def side_pair(mode, role):')
    text = edit(text,'return side[a["width"]//5]', '''w = a["width"]//5
                    override = cert.get('roleMap',{}).get(f'{w},{l},{r},{role}')
                    if override is not None:
                        return tuple(cert['bookCounts'][override])
                    return tuple(map(int,cert.get('sharedCounts', cert['sideCounts'])[str(w)]))''')
    return edit(text,'side_pair(h)\n                jv,qv = side_pair(v)','side_pair(h,0)\n                jv,qv = side_pair(v,1)')


def patch_dag(text,ns):
    text = edit(text,'def side(i,mode):','def side(i,mode,book_id=None):')
    text = text.replace('i,mode]', 'i,mode,book_id]').replace('(i,mode) in side_memo','(i,mode,book_id) in side_memo')
    text = edit(text,'name=f"side{i}_{mode}"','name=f"side{i}_{mode}" + (f"_book{book_id}" if book_id is not None else "")')
    text = edit(text,'j,q=sidecounts[k]','j,q=sidecounts[k] if book_id is None else cert["bookCounts"][book_id]')
    text = edit(text,'P=f"FalsifaiC7.Mixed700.Side{k}Code"',f'P=f"FalsifaiC7.Mixed700.Side{{k}}Code" if book_id is None else cert["bookNamespaces"][book_id]+f".Side{{k}}Code"')
    return edit(text,'hs,vs=side(l,h),side(l,v)', '''w=width(l)
            def for_role(mode,role):
                book_id=cert.get('roleMap',{}).get(f'{w},{l},{r},{role}') if mode=='flat' else None
                return side(l,mode,book_id)
            hs,vs=for_role(h,0),for_role(v,1)''')


def generate(fml, ahmed, sparks, role_path, output, name, reuse=None):
    if not re.fullmatch('[A-Z][A-Za-z0-9]*',name):
        raise ValueError('Extension name must be a Lean identifier')
    core = fml/'FalsifaiC7/Mixed700'
    ref = fml.parent/'updates/stage26-mixed/certificate.json'
    candidate = load(ref,BASE_CERT)
    role = load(role_path)
    books,requests= select_books(load(ahmed/'data/improved-books.json',AHMED),
                                  load(sparks/'updates/2026-12-07/certificate.json',SPARKS),candidate,role)
    if output.exists():
        raise FileExistsError(output)
    stage = output/'work/formalization'
    raw_modules = stage/'FalsifaiC7/Mixed700'
    raw_modules.mkdir(parents=True)
    cert_dir = output/'work/updates/stage26-mixed'
    cert_dir.mkdir(parents=True)
    for fname in ('certificate.json','upstream'):
        (output/'work'/fname).symlink_to(fml.parent/fname)
    nspace = BASE+'.'+name
    final = output/'lean'/Path(*nspace.split('.'))
    final.mkdir(parents=True)
    (stage/'generate_recursive.py').write_text(patch_recursive((fml/'generate_recursive.py').read_text()))
    bindings=[]
    previous=[] if reuse is None else load(reuse/'books.json')
    for b in books:
        rows=sorted(b['rows'])
        saved=next((item for item in previous if item['k']==b['k'] and item['counts']==b['counts'] and
                    item['rows']==[list(r) for r in rows]),None)
        if saved is None:
            saved={'namespace':nspace+f'.Book{b["id"]}', 'module':'Stage26'+name+f'.Book{b["id"]}',
                   'k':b['k'],'counts':b['counts'],'rows':rows}
        bindings.append(saved)
    (output/'books.json').write_text(json.dumps(bindings,separators=(',',':'))+'\n')
    candidate_role = dict(candidate, M=role['M'],root=role['lower'],sharedCounts=deepcopy(candidate['sideCounts']),
                          roleMap={','.join(map(str,key)):idx for key,idx in requests.items()},
                          bookCounts=[b['counts'] for b in books],bookNamespaces=[b['namespace'] for b in bindings])
    numeric_script='generate_x002_independent_arithmetic.py'
    side_script='generate_x002_side_integration.py'
    sep_script='generate_x002_side_codes.py'
    fast_script='generate_x002_fast_scan.py'
    factor_script='generate_x002_factors.py'
    dag_script='generate_x002_physical_dag.py'
    def save_certificate(obj):
        data = (json.dumps(obj,separators=(',',':'))+'\n').encode()
        (cert_dir/'certificate.json').write_bytes(data)
        return hashlib.sha256(data).hexdigest()
    def emit(script,sha,ks,terminal):
        text = (fml/script).read_text().replace(BASE_CERT,sha)
        if script == factor_script:
            text=text.split('ns="FalsifaiC7.Mixed700"')[0]
        if script in (numeric_script,side_script,sep_script,fast_script):
            text=edit(text,'for k in range(3,10):',f'for k in {ks!r}:')
        if script==sep_script and ks:
            text=edit(text,'assert m==[22, 59, 175, 521, 1408, 4142, 13883][k-3]',f'assert m=={len(active["rows"][str(ks[0])])}')
        if script==numeric_script and not terminal:
            start=text.index('targets=numeric("TerminalNumeric"');end=text.index('for k in ',start)
            text=text[:start]+'targets=[]\n'+text[end:]
        if script==dag_script:
            text=patch_dag(text,nspace).replace(candidate['root'],role['lower'])
        (stage/script).write_text(text)
    for b in books:
        if not bindings[b['id']]['namespace'].startswith(nspace+'.'):
            continue
        k=b['k']; bookname='Book'+str(b['id']); ks=[k]
        active=deepcopy(candidate_role)
        active['rows'][str(k)]=b['rows']; active['sideCounts'][str(k)]=b['counts']
        sha=save_certificate(active)
        for script in (factor_script,numeric_script,side_script,sep_script,fast_script):
            emit(script,sha,ks,False)
        for script in (numeric_script,side_script,fast_script):
            execute(script,stage)
        sub=final/bookname; sub.mkdir()
        pattern=BASE+f'.Side{k}'
        for p in raw_modules.glob(f'Side{k}*.lean'):
            (sub/p.name).write_text(p.read_text().replace(pattern,nspace+'.'+bookname+f'.Side{k}'))
    sha=save_certificate(candidate_role)
    for script in (factor_script,numeric_script,dag_script):
        emit(script,sha,[],True)
    for script in (numeric_script,dag_script):
        execute(script,stage)
    def term_names(s):
        return s.replace(BASE+'.TerminalNumeric',nspace+'.TerminalNumeric')
    for p in raw_modules.glob('TerminalNumeric*.lean'):
        (final/p.name).write_text(term_names(p.read_text()))
    # Share all unchanged leading node chunks through the frozen namespace.
    dagout=final/'GeneratedDAG'; dagout.mkdir()
    generated=raw_modules/'GeneratedDAG'
    ds=BASE+'.GeneratedDAG'; target=nspace+'.GeneratedDAG'
    def body(p):
        return p.read_text().split('set_option exponentiation.threshold 50000\n',1)[1]
    first=0
    while body(generated/f'Nodes{first}.lean') == body(core/f'GeneratedDAG/Nodes{first}.lean'):
        first+=1
    for p in generated.glob('*.lean'):
        match=re.fullmatch(r'Nodes(\d+)',p.stem)
        if match and int(match[1])<first:
            continue
        s=term_names(p.read_text()).replace(ds,target)
        s=s.replace('namespace '+target+'\n','namespace '+target+'\nopen '+ds+'\n')
        if match and int(match[1])==first:
            if first:
                s=edit(s,'import '+target+'.Nodes'+str(first-1),'import '+ds+'.Nodes'+str(first-1))
            inject=[nspace+'.TerminalNumericData']+[binding['module']+f'.Side{binding["k"]}Physical' for binding in bindings]
            s=''.join('import '+item+'\n' for item in inject)+s
        s=s.replace(BASE+'.TerminalFinal',nspace+'.TerminalFinal').replace(BASE+'.capacityFromPhysical',nspace+'.capacityFromPhysical')
        (dagout/p.name).write_text(s)
    terminal=term_names((core/'TerminalFinal.lean').read_text()).replace(BASE+'.Endpoint',nspace+'.Endpoint')
    endpoint=(core/'Endpoint.lean').read_text()
    def move(s):
        return s.replace('namespace '+BASE+'\n','namespace '+nspace+'\n').replace('end '+BASE+'\n','end '+nspace+'\n').replace(candidate['root'],role['lower'])
    (final/'TerminalFinal.lean').write_text(move(terminal))
    old_q=candidate['root'].replace('.',''); q=role['lower'].replace('.','')
    # Derive the strict rational intermediary per endpoint, since the next
    # digit of the new 700th root can be 0.
    digits=31
    while (int(q)*10**(digits-30)+1)**700 > int(role['M'])*10**(700*digits):
        digits+=1
    plus=str(int(q)*10**(digits-30)+1)
    endpoint=move(endpoint).replace(candidate['M'],role['M']).replace(old_q+'1',plus).replace(old_q,q).replace('10 ^ 31',f'10 ^ {digits}')
    (final/'Endpoint.lean').write_text(endpoint)
    (final/'ReleaseGate.lean').write_text(f'''import {target}.Final
namespace {nspace}
theorem certifiedLowerBound : ({role['lower']} : ℝ) < ShannonBounds.shannonCapacity (SimpleGraph.cycleGraph 7) :=
  GeneratedDAG.c7LowerBound
#print axioms certifiedLowerBound
end {nspace}
''')
    # Lean resolves a package's first name component to one import root. Give
    # the new files their own top-level module name while retaining the proof
    # namespace. This shares the old FalsifaiC7 library without shadowing it.
    module_root='Stage26'+name
    for p in final.rglob('*.lean'):
        p.write_text(re.sub('^import '+re.escape(nspace)+r'(?=\.|$)', 'import '+module_root,p.read_text(),flags=re.M))
    final.rename(output/'lean'/module_root)
    info={'module':module_root,'namespace':nspace,'root':role['lower'],'M':role['M'],'first_new_node_chunk':first,
          'roles':[{'key':key,'book':idx} for key,idx in requests.items()],'books':[{k:v for k,v in b.items() if k!='rows'}|{'rows':len(b['rows'])} for b in books],
          'generated_sources':len(list((output/'lean'/module_root).rglob('*.lean'))), 'reused_books':[i for i,b in enumerate(bindings) if not b['namespace'].startswith(nspace+'.')]}
    (output/'preparation.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(info))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('formalization','ahmed','sparks','masks','output'):
        parser.add_argument(key,type=Path)
    parser.add_argument('--name',default='RoleSeven')
    parser.add_argument('--reuse-extension',type=Path)
    args=parser.parse_args();generate(*(getattr(args,k).resolve() for k in ('formalization','ahmed','sparks','masks','output')),args.name,args.reuse_extension)
