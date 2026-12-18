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
    assert auth['cycle4ChangesSHA256'] == sha(base)
    assert auth['cycle4RowsSHA256'] == '4210bd34ef62b1918bbe3305dc8605e0891db44d4a1f9328821ad6853c5e8985'
    assert sha(change) == '435bda9fa308a84be036fb365ce34d2c0d14565a781fa90f327d68348557ca92'
    assert ref['input_sha256'] == sha(change)
    assert (auth['M'], auth['root']) == (ref['M'],ref['root'])
    assert re.fullmatch(r'[0-9]+\.[0-9]{30}', ref['root'])
    assert re.fullmatch(r'[0-9]+\.[0-9]{30}', base_obj['root'])
    source.write_text(f"""import Std

namespace Cycle5EndpointNumbers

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

end Cycle5EndpointNumbers
""")
    started=time.monotonic()
    work.mkdir(parents=True,exist_ok=True)
    obj=work/'Cycle5EndpointNumbers.olean'
    env=dict(os.environ,PATH=str(binary)+os.pathsep+os.environ['PATH'],LEAN_PATH=str(work),LEAN_NUM_THREADS='1')
    def run(cmd):
        return subprocess.run(cmd,check=True,text=True,env=env,cwd=work,stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT).stdout
    output=run([binary/'lean','-j','1','--root',source.parent,'-o',obj,source])
    expected={'Cycle5EndpointNumbers.strictRootBracket','Cycle5EndpointNumbers.strictPriorComparison'}
    names=set(re.findall(r"'([^']+)' does not depend on any axioms",output))
    assert names==expected,output
    standalone=run([binary/'leanchecker','-v','Cycle5EndpointNumbers'])
    report.write_text(json.dumps({'root':ref['root'],'M':ref['M'],'priorRoot':base_obj['root'],
        'priorM':base_obj['M'],'dimension':700,'denominator':'10^30',
        'axioms':{k:[] for k in sorted(names)},'standaloneModule':'Cycle5EndpointNumbers',
        'standaloneOutput':standalone.strip(),'lean':run([binary/'lean','--version']).strip(),
        'sourceSHA256':sha(source),'objectSHA256':sha(obj),'inputSHA256':{
        'physical_changes.json':sha(base),'joint_physical.json':sha(change),
        independent.name:sha(independent)},'seconds':round(time.monotonic()-started,3)},indent=2)+'\n')


if __name__=='__main__':
    main()
