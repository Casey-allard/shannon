#!/usr/bin/env python3
"""Lead qd-pod4 R2-4: inventory/hash of Pod1 round-1 VQ artifacts and round-2 interface status (read-only)."""
import hashlib, json, os, sys
import numpy as np
ROOT = '/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough'
P1 = os.path.join(ROOT, 'runs/round1/pod1_quantum_upper/agents/qd-pod1')
R2 = os.path.join(ROOT, 'runs/round2/pod1_quantum_upper_vq')
def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()
files = ['outputs/vq_blocks.npz', 'outputs/vq_blocks_meta.json', 'outputs/vq_blocks_at_scs.json',
         'outputs/vq_block_probe.json', 'scripts/build_vq_blocks.py', 'scripts/test_vq_block.py',
         'outputs/scs_vq_probe.json', 'outputs/reduction_summary.json', 'outputs/Aord_clean.npz']
out = {'pod1_round1_hashes': {}}
for rel in files:
    p = os.path.join(P1, rel)
    out['pod1_round1_hashes'][rel] = {'exists': os.path.exists(p), 'size': os.path.getsize(p) if os.path.exists(p) else None,
                                      'sha256': sha(p) if os.path.exists(p) else None}
# vq blocks inventory
p = os.path.join(P1, 'outputs/vq_blocks.npz')
z = np.load(p)
inv = []
for k in sorted(z.files, key=lambda s: int(s[1:])):
    a = z[k]
    inv.append({'key': k, 'shape': list(a.shape), 'dtype': str(a.dtype), 'nnz': int(np.count_nonzero(a)),
                'min': float(a.min()), 'max': float(a.max())})
out['vq_blocks_npz'] = {'keys': z.files, 'arrays': inv, 'total_rows': int(sum(a['shape'][0] for a in inv))}
with open(os.path.join(P1, 'outputs/vq_blocks_meta.json')) as fh:
    meta = json.load(fh)
out['meta'] = meta
out['round2_interface_files'] = sorted(os.listdir(R2)) if os.path.isdir(R2) else None
out['round2_present'] = os.path.exists(os.path.join(R2, 'VQ_MODEL_INTERFACE.md'))
with open('lead_vq_inventory.json', 'w') as fh:
    json.dump(out, fh, indent=2)
print(json.dumps({k: (v if k not in ('meta','vq_blocks_npz') else '...') for k, v in out.items()}, indent=2)[:3000])
print('total_rows', out['vq_blocks_npz']['total_rows'])
