"""Replay the authors' integer verifier with a proposed depth and numerator.

Use a clean checkout of the pinned Ocean directory. This imports its code.
The resulting arithmetic is conditional on its compiler and separation rules.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

MANIFEST = 'ec6c8afaf5869671c22ce1d021335f5a463e5123787589e86464550f9be31169'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('ocean', type=Path)
parser.add_argument('depth', type=int)
parser.add_argument('numerator', type=int, help='units of 10^-14')
parser.add_argument('--retuned', action='store_true')
args = parser.parse_args()
root = args.ocean.resolve()
manifest = (root / 'SHA256SUMS').read_bytes()
if sha256(manifest).hexdigest() != MANIFEST:
    sys.exit('Incorrect manifest')
for entry in manifest.decode().splitlines():
    expected, name = entry.split('  ', 1)
    if sha256((root / name).read_bytes()).hexdigest() != expected:
        sys.exit(f'Incorrect digest for {name}')
doc = json.loads((root / 'witness/schedule.json').read_bytes())
if not 0 < args.depth or not 3*10**14 < args.numerator < 4*10**14:
    parser.error('Expected positive depth and a test rate between 3 and 4')
if args.retuned:
    data = Path(__file__).resolve().parents[1] / 'data/ocean_terminal.json'
    doc['terminal'] = json.loads(data.read_bytes())
routes = doc['routes']
doc['routes'] = routes[:args.depth] + [routes[-1]] * max(0, args.depth-len(routes))
doc['depth'] = args.depth
whole, fraction = divmod(args.numerator, 10**14)
with TemporaryDirectory() as tmp:
    path = Path(tmp)
    (path / 'schedule.json').write_text(json.dumps(doc, separators=(',', ':')))
    (path / 'rate.txt').write_text(f'{whole}.{fraction:014d}\n')
    subprocess.run([sys.executable, '-B', '-I', str(root / 'witness/verify_compass.py'),
                    'integer', tmp], check=True)
