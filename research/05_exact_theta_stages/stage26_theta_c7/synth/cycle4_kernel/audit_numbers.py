"""Generate the endpoint's exact integer comparison and run both Lean kernel checks."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ['baseline', 'change_packet', 'independent', 'lean_bin', 'work', 'source', 'report']:
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    base, change, independent, binary, work, source, report = (
        getattr(args,key).resolve() for key in vars(args))
    base_obj, auth, ref = [json.loads(p.read_text()) for p in (base, change, independent)]
    assert ref['point_exchanges_sha256'] == sha(change)
    assert auth['baselineSHA256'] == sha(base)
    appended = independent.with_name('physical_rows.json')
    assert auth['appendSHA256'] == ref['physical_rows_sha256'] == sha(appended)
    assert (auth['M'], auth['root']) == (ref['M'], ref['root'])
    assert int(base_obj['M']) == int(ref['baselineM'])
    assert re.fullmatch(r'[0-9]+\.[0-9]{30}', ref['root'])
    assert re.fullmatch(r'[0-9]+\.[0-9]{30}', base_obj['root'])
    source.write_text(f"""import Std

namespace Cycle4EndpointNumbers

set_option exponentiation.threshold 50000

def mass : Nat := {int(ref['M'])}
def priorMass : Nat := {int(base_obj['M'])}
def numerator : Nat := {int(ref['root'].replace('.',''))}
def priorNumerator : Nat := {int(base_obj['root'].replace('.',''))}
def denominator : Nat := 10 ^ 30

theorem strictRootBracket :
    numerator ^ 700 < mass * denominator ^ 700 ∧
      mass * denominator ^ 700 < (numerator + 1) ^ 700 := by decide +kernel

theorem strictPriorComparison :
    priorMass < mass ∧ priorNumerator < numerator ∧
      priorMass * denominator ^ 700 < numerator ^ 700 := by decide +kernel

#print axioms strictRootBracket
#print axioms strictPriorComparison

end Cycle4EndpointNumbers
""")
    started=time.monotonic()
    work.mkdir(parents=True,exist_ok=True)
    obj=work/'Cycle4EndpointNumbers.olean'
    env=dict(os.environ,PATH=str(binary)+os.pathsep+os.environ['PATH'],LEAN_PATH=str(work),LEAN_NUM_THREADS='1')
    def run(cmd):
        return subprocess.run(cmd,check=True,text=True,env=env,cwd=work,stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT).stdout
    output=run([binary/'lean','-j','1','--root',source.parent,'-o',obj,source])
    expected={'Cycle4EndpointNumbers.strictRootBracket','Cycle4EndpointNumbers.strictPriorComparison'}
    names=set(re.findall(r"'([^']+)' does not depend on any axioms",output))
    assert names==expected,output
    standalone=run([binary/'leanchecker','-v','Cycle4EndpointNumbers'])
    report.write_text(json.dumps({'root':ref['root'],'M':ref['M'],'priorRoot':base_obj['root'],
        'priorM':base_obj['M'],'dimension':700,'denominator':'10^30',
        'axioms':{k:[] for k in sorted(names)},'standaloneModule':'Cycle4EndpointNumbers',
        'standaloneOutput':standalone.strip(),'lean':run([binary/'lean','--version']).strip(),
        'sourceSHA256':sha(source),'objectSHA256':sha(obj),'inputSHA256':{
        'cycle3_appended_rows.json':sha(base),'physical_changes.json':sha(change),
        'result.json':sha(independent),'physical_rows.json':sha(appended)},'seconds':round(time.monotonic()-started,3)},indent=2)+'\n')


if __name__=='__main__':
    main()
