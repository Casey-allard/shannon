import json, os
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sub=json.load(open(ROOT/'submission.json'))
allowed={'proved','computer_assisted','numerical','conjecture','refuted'}
for c in sub['claims']: assert c['status'] in allowed
missing=[a for a in sub['artifacts'] if not (ROOT/a.split('c7-a-w4/')[-1]).exists()]
print('claims',len(sub['claims']),'artifacts',len(sub['artifacts']),'missing',missing)
assert not missing and (ROOT/'README.md').exists()
print('VALIDATION PASS')
