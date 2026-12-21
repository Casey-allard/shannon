"""Build Pod-5 Round-1 deliverables: ROSTER.json, LEAN_INVENTORY.json/md,
POD_REPORT.json/md, README.md.  Reads agent dirs and strict verifier output.
Run from pod5_lean root:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error tools/build_deliverables.py
"""
import os, re, json, hashlib, subprocess, sys, glob

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
CAMPAIGN = os.path.abspath(os.path.join(ROOT, '..', '..', '..'))
AGENTS = ['qd-pod5'] + ['qd-p5-w%02d' % i for i in range(1, 24)]
LEAD_PRIMARY = 'Pod5LeadR2Master.lean'

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for ch in iter(lambda: f.read(1 << 20), b''):
            h.update(ch)
    return h.hexdigest()

def parse_compile_log(text):
    ax = {}
    for line in text.splitlines():
        m = re.match(r"^'([^']+)' depends on axioms: \[(.*?)\]\s*$", line)
        if m:
            names = [x.strip() for x in m.group(2).split(',') if x.strip()]
            ax[m.group(1)] = names
            continue
        m = re.match(r"^'([^']+)' does not depend on any axioms\s*$", line)
        if m:
            ax[m.group(1)] = []
    return ax

def find_submission_info(path):
    info = {}
    if os.path.isfile(path):
        try:
            with open(path) as f:
                info = json.load(f)
        except Exception:
            info = {}
    return info

agents = []
for name in AGENTS:
    d = os.path.join(ROOT, 'agents', name)
    primary = LEAD_PRIMARY if name == 'qd-pod5' else name + '.lean'
    p = os.path.join(d, primary)
    rec = {
        'agent': name, 'role': 'lead' if name == 'qd-pod5' else 'worker',
        'dir': os.path.relpath(d, ROOT), 'primary_module': primary,
        'primary_exists': os.path.isfile(p),
        'required': {}, 'declarations': 0, 'axiom_free': 0,
        'axiom_union': [], 'axioms_map': {},
        'manifest_declared': 0, 'manifest_ok': None, 'timing': None,
    }
    for fn in ['README.md', 'submission.json', 'compile.log', 'axioms.log', 'exit_code.txt', 'lean_manifest.json']:
        rec['required'][fn] = os.path.isfile(os.path.join(d, fn))
    if os.path.isfile(p):
        rec['primary_sha256'] = sha(p)
        rec['primary_bytes'] = os.path.getsize(p)
    clog = os.path.join(d, 'compile.log')
    if os.path.isfile(clog):
        with open(clog, errors='replace') as f:
            text = f.read()
        ax = parse_compile_log(text)
        rec['axioms_map'] = ax
        rec['declarations'] = len(ax)
        rec['axiom_free'] = sum(1 for v in ax.values() if not v)
        rec['axiom_union'] = sorted(set(a for v in ax.values() for a in v))
        rec['compile_log_bytes'] = len(text.encode())
        # detect error lines
        rec['compile_log_errors'] = sum(1 for ln in text.splitlines() if ': error' in ln or ln.startswith('error'))
        rec['compile_log_warnings'] = sum(1 for ln in text.splitlines() if ': warning' in ln)
    man = os.path.join(d, 'lean_manifest.json')
    if os.path.isfile(man):
        try:
            with open(man) as f:
                m = json.load(f)
            rec['claim_id'] = m.get('claim_id')
            rec['manifest_kind'] = m.get('manifest_kind')
            decls = set()
            for e in m.get('files', []):
                decls.update(e.get('declarations', []))
            rec['manifest_declared'] = len(decls)
            rec['manifest_hashes_ok'] = all(
                os.path.isfile(os.path.join(d, e.get('path', ''))) and
                sha(os.path.join(d, e.get('path', ''))) == e.get('sha256')
                for e in m.get('files', []))
            rec['manifest_axioms_count'] = len(m.get('axioms', {}))
        except Exception as exc:
            rec['manifest_parse_error'] = str(exc)
    # timing files
    for tf in ['compile.time', 'time.log', 'compile_time.txt']:
        tp = os.path.join(d, tf)
        if os.path.isfile(tp):
            with open(tp, errors='replace') as f:
                t = f.read().strip()
            if t:
                rec['timing'] = t[:500]
                break
    sub = find_submission_info(os.path.join(d, 'submission.json'))
    rec['submission_status'] = sub.get('status', sub.get('result', None))
    rec['submission_scope'] = sub.get('scope', sub.get('honest_scope', None))
    agents.append(rec)

# Run strict verifier over all existing manifests (no rerun; lead pass)
manifest_paths = [os.path.join(ROOT, a['dir'], 'lean_manifest.json') for a in agents
                  if a['required']['lean_manifest.json']]
verify_out = os.path.join(ROOT, 'tools', 'verify_all_r2.json')
cmd = [sys.executable, '-B', '-W', 'error',
       os.path.join(CAMPAIGN, 'checks', 'verify_lower_and_quantum.py'),
       '--json-out', verify_out]
for mp in manifest_paths:
    cmd += ['--manifest', mp]
env = dict(os.environ); env['CUDA_VISIBLE_DEVICES'] = ''
r = subprocess.run(cmd, capture_output=True, text=True, env=env)
verify_summary = {'returncode': r.returncode, 'tool': 'verify_lower_and_quantum.py v1.1.0'}
vmap = {}
if os.path.isfile(verify_out):
    with open(verify_out) as f:
        vj = json.load(f)
    verify_summary.update(vj.get('summary', {}))
    for res in vj.get('results', []):
        mp = os.path.abspath(res.get('path', ''))
        vmap[mp] = res
    verify_summary['result_count'] = len(vj.get('results', []))
else:
    verify_summary['stderr'] = r.stderr[-2000:]
for a, mp in zip([a for a in agents if a['required']['lean_manifest.json']], manifest_paths):
    res = vmap.get(os.path.abspath(mp))
    if res is not None:
        a['manifest_ok'] = bool(res.get('ok'))
        a['verifier_status'] = res.get('status')
        a['verifier_checks_failed'] = sum(1 for c in res.get('checks', []) if not c.get('ok'))
        a['verifier_checks_total'] = len(res.get('checks', []))
with open(os.path.join(ROOT, 'tools', 'verify_all_r2_stdout.txt'), 'w') as f:
    f.write(r.stdout[-200000:])

# forbidden/binary hygiene scan inside pod5_lean
bad_files = []
for base, dirs, files in os.walk(ROOT):
    for fn in files:
        if fn.endswith(('.pyc', '.olean', '.o', '.so', '.dylib')) or fn == '.DS_Store':
            bad_files.append(os.path.relpath(os.path.join(base, fn), ROOT))
hygiene = {'binary_or_pycache_files': bad_files,
           'pycache_dirs': [os.path.relpath(os.path.join(b, d), ROOT)
                            for b, ds, _ in os.walk(ROOT) for d in ds if d == '__pycache__']}

roster = {
    'campaign': '2026-12-21_144agent-quantum-decision-and-d10-breakthrough',
    'pod': 'pod5_lean', 'task': 'task-39', 'timeline_tree': 'tree-a7e8c2de89848c9d',
    'lead': 'qd-pod5', 'headcount': len(agents),
    'workers': [a['agent'] for a in agents if a['role'] == 'worker'],
    'worker_count': len([a for a in agents if a['role'] == 'worker']),
    'members': [{'agent': a['agent'], 'role': a['role'], 'dir': a['dir'],
                 'primary_module': a['primary_module']} for a in agents],
    'note': 'Exactly 23 direct workers spawned in one parallel batch; no backups or additional workers.',
}
with open(os.path.join(ROOT, 'ROSTER.json'), 'w') as f:
    json.dump(roster, f, indent=1)

all_ok = all(a['required']['lean_manifest.json'] and a['manifest_ok'] and a['primary_exists']
             and all(a['required'].values()) for a in agents)
tot = {
    'agents': len(agents),
    'complete_agents': sum(1 for a in agents if all(a['required'].values()) and a['primary_exists']),
    'primary_modules_present': sum(1 for a in agents if a['primary_exists']),
    'manifests_present': sum(1 for a in agents if a['required']['lean_manifest.json']),
    'manifests_verified': sum(1 for a in agents if a['manifest_ok']),
    'declarations_printed': sum(a['declarations'] for a in agents),
    'axiom_free_declarations': sum(a['axiom_free'] for a in agents),
    'axiom_union': sorted(set(x for a in agents for x in a['axiom_union'])),
    'compile_log_errors': sum(a.get('compile_log_errors', 0) for a in agents),
    'compile_log_warnings': sum(a.get('compile_log_warnings', 0) for a in agents),
    'verifier_summary': verify_summary,
    'hygiene': hygiene,
    'all_24_complete_and_verified': all_ok,
}
inventory = {'pod': 'pod5_lean', 'task': 'task-39', 'timeline_tree': 'tree-a7e8c2de89848c9d',
             'totals': tot, 'agents': agents}
with open(os.path.join(ROOT, 'LEAN_INVENTORY.json'), 'w') as f:
    json.dump(inventory, f, indent=1)

# markdown inventory
md = []
md.append('# Pod 5 Round-1 Lean inventory — O(M) certificates and exact rational Farkas verifier\n')
md.append('Campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough` · tree `tree-a7e8c2de89848c9d` · shared task `task-39`\n')
md.append('- Agents: **%d** (1 lead + 23 direct workers, exactly as assigned)' % tot['agents'])
md.append('- Primary modules present: **%d/%d**' % (tot['primary_modules_present'], tot['agents']))
md.append('- Complete agent dirs (README+submission+logs+manifest): **%d/%d**' % (tot['complete_agents'], tot['agents']))
md.append('- Strict v1.1.0 manifests verified (lead no-rerun pass): **%d/%d**' % (tot['manifests_verified'], tot['manifests_present']))
md.append('- Declarations with `#print axioms`: **%d** (%d axiom-free)' % (tot['declarations_printed'], tot['axiom_free_declarations']))
md.append('- Axiom union: `%s` (allowed `propext, Classical.choice, Quot.sound`)' % ', '.join(tot['axiom_union']))
md.append('- Compile-log errors/warnings: **%d/%d**' % (tot['compile_log_errors'], tot['compile_log_warnings']))
md.append('- Verifier summary: `%s`' % json.dumps(verify_summary))
md.append('- Hygiene scan: `%s`\n' % json.dumps(hygiene))
md.append('| agent | primary module | decls | axiom-free | axioms | manifest verified | complete |')
md.append('|---|---|---:|---:|---|---|---|')
for a in agents:
    complete = all(a['required'].values()) and a['primary_exists']
    md.append('| `%s` | `%s` | %d | %d | %s | %s | %s |' % (
        a['agent'], a['primary_module'], a['declarations'], a['axiom_free'],
        ', '.join(a['axiom_union']) if a['axiom_union'] else 'none',
        a['manifest_ok'], complete))
md.append('')
with open(os.path.join(ROOT, 'LEAN_INVENTORY.md'), 'w') as f:
    f.write('\n'.join(md))

print(json.dumps(tot, indent=1))
