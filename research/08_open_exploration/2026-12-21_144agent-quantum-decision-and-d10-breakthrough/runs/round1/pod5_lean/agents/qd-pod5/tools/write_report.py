"""Generate POD_REPORT.json/md and root README.md for pod5_lean from inventory."""
import os, json, hashlib, datetime

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
with open(os.path.join(ROOT, 'LEAN_INVENTORY.json')) as f:
    inv = json.load(f)
with open(os.path.join(ROOT, 'ROSTER.json')) as f:
    roster = json.load(f)
tot = inv['totals']
agents = {a['agent']: a for a in inv['agents']}

role_notes = {
 'qd-pod5': 'Lead master: full d10 M=134705 packing via exact 5-rectangle decomposition + included d5 M=367 bitmask proof; composition theorems rectPacking/rectCross/unionPacking/conflict_cat_iff; 38 axiom-audited declarations.',
 'qd-p5-w01': 'Generic O(M) spatial-bucket independence checker: prefix buckets, soundness AND completeness (`checker_iff_packing`), key-nearness coverage lemmas; 40 declarations.',
 'qd-p5-w02': 'FULL d5 M=367 kernel certificate: 2-prefix spatial-bucket checker (49 buckets, sizes 6-9), 12,172 candidate pair checks vs 67,161 naive; soundness chain bucketCheck_sound -> Packing; 36 declarations.',
 'qd-p5-w03': 'FULL d5 M=367 independent kernel certificate: base-7 bitmask conflict-ball checker (7^5 bits; 243-bit ball per point; p5FastCheck_sound), zero pair tests; 41 declarations.',
 'qd-p5-w04': 'FULL d6 M=1120 kernel certificate: depth-5 prefix trie, 772 buckets, 1,569 close bucket pairs, 3,223 candidate point pairs (194x reduction from 626,640); 43,416 close evaluations; 30 declarations.',
 'qd-p5-w05': 'FULL d6 M=1120 independent kernel certificate (alternative slice/checker implementation); see agent README for method and candidate counts.',
 'qd-p5-w06': 'Generic composition library for Z7^d packings: product, append/union, rectangle-pair/rectUnion, cross-free criteria, shifted product/translate; 38 declarations.',
 'qd-p5-w07': 'Exact d10 M=134705 structural analysis (6 atoms / 7-block refinement / 5 maximal rectangles, 204/204 standalone checks) + generic Lean rectangle-union packing theorem; 24 declarations.',
 'qd-p5-w08': 'Independent d10 M=134705 attempt: exact rectangle decomposition + generic transport/factor lemmas; full concrete kernel module attempt terminated exit143 at 312s wall (honestly recorded, not claimed); clean proved subset shipped.',
 'qd-p5-w09': 'FULL independent kernel certificate for d10 M=134705: 7 product blocks over six d5 factor sets + base-13 bitmask reflection (5 heavy kernel checks); 214 axiom-audited declarations; compile 368s wall/70.7s user; verified.',
 'qd-p5-w10': 'FULL d8 M=12143 bonus kernel certificate via recursive prefix-trie checker + reusable Lean certificate compiler; 27 declarations; intermediate seed below d8 threshold 12721.',
 'qd-p5-w11': 'Generic prefix-bucket certificate format (`Pod5.Bucket d k`, p5CertCheck) with generic soundness and complexity accounting (candidate pair bounds, 3^k neighbor keys); 88 declarations.',
 'qd-p5-w12': 'Cyclic boundary and canonical bucket-pair coverage library: cyc_lt_two_iff, conflict symmetry/irreflexivity, prefix gap lemmas, cycBucketPairs/candidateBucketPairs exact coverage incl. wrap; 92 declarations.',
 'qd-p5-w13': 'Exact rational matrix algebra core over Rat: matrices, transpose, multiplication, bilinear/quadratic forms, trace, Fubini/linearity, Gram and LDL quadratic form identities; 128 declarations.',
 'qd-p5-w14': 'Exact rational LDL^T/Cholesky PSD theorem: A = L D L^T, D>=0 => PSD; closure under sum/diagonal/congruence; concrete 2x2 and 3x3 kernel-checked factorizations; 45 declarations.',
 'qd-p5-w15': 'Exact rational Gram/sum-of-squares PSD theorem: A = B^T B => PSD via x^T A x = sum squares; rank-one/converse/congruence; concrete examples; 83 declarations.',
 'qd-p5-w16': 'Exact rational Farkas infeasibility theorems (equality, inequality, cone-dual forms), sum_nonneg_contradiction, PSD SDP combined form, toy inconsistent examples; 49 declarations.',
 'qd-p5-w17': 'Executable exact-rational symmetric PSD checker (fixed-order diagonal LDL^T with Schur complement and zero-row dropping), soundness for all symmetric matrices, PD completeness, accepted/rejected kernel examples; 68 declarations.',
 'qd-p5-w18': 'Executable exact rational Cholesky/LDL and Gram checker with proved soundness (`checkLDL_sound`, `checkGram_sound`, exact iff specs), kernel examples incl. singular rank-3 4x4, rejected cases; 76 declarations.',
 'qd-p5-w19': 'Exact SDP/Farkas infeasibility semantics: affine moment matrix trace contraction, Gram-PSD dual Y, sdp_infeasible_of_farkas(+delta), linear Farkas elimination, toy 2x2 rational SDP; 32 declarations.',
 'qd-p5-w20': 'Exact Q(zeta7) arithmetic core: canonical 6-coefficient field modulo Phi7, ring laws, conjugation involution, real subfield, sum-of-squares positivity, kernel identities zeta^7=1, Phi7(zeta)=0; 99 declarations.',
 'qd-p5-w21': 'Exact rational and complex-rational POVM/Gram checker with soundness: Gram factorization G=B^T B, conflict-edge zero, completeness sum E=I, trace orthogonality; toy code; 52 declarations.',
 'qd-p5-w22': 'Rational Schur-complement PSD library: block completion identity, forward/converse PSD transfer, LDL inverse/block completion, 2x2 PSD criterion (with corrected a=0 case), examples; 90 declarations.',
 'qd-p5-w23': 'End-to-end exact rational verifier validation: Python Fraction reference checker (20/20 selftests), Lean PSD/Cholesky/Farkas/SDP concrete fixtures (16 declarations), Pod-1 export tooling + INTEGRATION_GUIDE; verified.',
}

def agent_row(name):
    a = agents[name]
    return {'agent': name, 'role': a['role'], 'primary_module': a['primary_module'],
            'primary_sha256': a.get('primary_sha256'),
            'declarations': a['declarations'], 'axiom_free': a['axiom_free'],
            'axiom_union': a['axiom_union'], 'manifest_ok': a['manifest_ok'],
            'complete': all(a['required'].values()) and a['primary_exists']}

missing_manifest = [n for n in roster['members'] and [m['agent'] for m in roster['members']] if agents[n]['manifest_ok'] is not True]
complete_count = sum(1 for a in inv['agents'] if all(a['required'].values()) and a['primary_exists'])
verified_count = sum(1 for a in inv['agents'] if a['manifest_ok'])
decl_count = sum(a['declarations'] for a in inv['agents'])
ax_free = sum(a['axiom_free'] for a in inv['agents'])
ax_union = sorted(set(x for a in inv['agents'] for x in a['axiom_union']))

report = {
 'pod': 'pod5_lean', 'task': 'task-39', 'timeline_tree': 'tree-a7e8c2de89848c9d',
 'campaign': '2026-12-21_144agent-quantum-decision-and-d10-breakthrough',
 'headcount': len(inv['agents']),
 'summary': {
   'complete_agents': complete_count,
   'manifests_verified_no_rerun_lead_pass': verified_count,
   'declarations_with_axioms': decl_count,
   'axiom_free_declarations': ax_free,
   'axiom_union': ax_union,
   'compile_errors': tot['compile_log_errors'],
   'compile_warnings': tot['compile_log_warnings'],
   'hygiene': tot['hygiene'],
   'all_manifest_verified': verified_count == len(inv['agents']),
 },
 'milestones': {
   'd5_M367_full_kernel_certificate': {
      'status': 'KERNEL-PROVEN',
      'modules': ['qd-p5-w02', 'qd-p5-w03', 'qd-pod5 (included p5Seed367_packing)'],
      'methods': ['2-prefix bucket partition, 12,172 candidate pairs (w02)', 'base-7 conflict-ball bitmask, zero pair tests (w03)', 'included in lead master (w03 code)'],
      'honest_scope': 'Finite seed only; 367^(1/5)=3.257866 < certified baseline 3.2588407547; no corridor move.'},
   'd6_M1120_full_kernel_certificate': {
      'status': 'KERNEL-PROVEN',
      'modules': ['qd-p5-w04', 'qd-p5-w05'],
      'methods': ['depth-5 trie, 3,223 candidate pairs / 43,416 close evaluations (w04)', 'independent alternative bundle (w05)'],
      'honest_scope': 'Intermediate record below baseline-beating d6 threshold M>=1198; no corridor move.'},
   'd10_M134705_full_kernel_certificate': {
      'status': 'KERNEL-PROVEN (lead master Pod5LeadMaster.lean; independent full certificate qd-p5-w09; qd-p5-w08 scoped conditional reduction, its full concrete attempt exit143 at 312s wall honestly not claimed)',
      'modules': ['qd-pod5 (Pod5LeadMaster.lean)', 'qd-p5-w09 (independent full 7-block bitmask certificate)', 'qd-p5-w08 (scoped conditional reduction)', 'qd-p5-w07 (structural analysis + generic rect-union)'],
      'methods': ['exact 5-rectangle decomposition S=(HxH)∪(ExC1)∪(B0xE)∪(FxG)∪(GpxF)', '7 factor packings via bitset decide; 8 crossOK factor-pair decides', 'generic rectPacking/rectCross/unionPacking lemmas'],
      'honest_scope': 'M=134705 < d10 threshold 135093; certification/structure only, no baseline move.'},
   'd8_M12143_bonus_full_kernel_certificate': {
      'status': 'KERNEL-PROVEN',
      'modules': ['qd-p5-w10'],
      'methods': ['recursive prefix-trie checker', 'reusable Lean certificate compiler'],
      'honest_scope': 'Intermediate seed below d8 threshold 12721; bonus, no corridor move.'},
   'oM_bucket_checker_generic_theory': {
      'status': 'KERNEL-PROVEN',
      'modules': ['qd-p5-w01', 'qd-p5-w11', 'qd-p5-w12', 'qd-p5-w06', 'qd-p5-w07'],
      'content': ['prefix-bucket checker soundness+completeness', 'explicit bucket certificate format with complexity accounting', 'cyclic wrap coverage and canonical unordered bucket pairs', 'product/rectangle/union composition and cross-free criteria']},
   'exact_rational_psd_cholesky_farkas_verifier': {
      'status': 'KERNEL-PROVEN INTERFACE (no concrete Pod-1 dual or Pod-2 POVM supplied in Round 1)',
      'modules': ['qd-p5-w13','qd-p5-w14','qd-p5-w15','qd-p5-w16','qd-p5-w17','qd-p5-w18','qd-p5-w19','qd-p5-w20','qd-p5-w21','qd-p5-w22','qd-p5-w23'],
      'content': ['rational matrix algebra core', 'LDL^T and Gram sum-of-squares PSD soundness', 'executable exact rational Cholesky and pivoting Schur checkers', 'Farkas infeasibility and SDP Farkas semantics', 'Schur complement block PSD library', 'Q(zeta7) exact arithmetic core', 'rational/complex POVM Gram checker', 'end-to-end Python Fraction reference + Lean fixtures + export tools'],
      'honest_scope': 'Proves soundness of exact rational/cyclotomic certificate checkers and interface; does NOT certify any numerical Pod-1 m=11 dual or Pod-2 m=11 POVM (none available under Round-1 isolation).'},
 },
 'open_items': [
   'No new Pod-3 record was supplied to Pod 5 during Round 1; the generic certificate format (w11) and compiler (w10) are ready for Round-2 instantiation.',
   'Concrete Pod-1 rational dual Farkas data and Pod-2 exact cyclotomic POVM data were not available in Round 1 (isolation); the verifier modules + export guide are ready for Round-2 kernel certification.',
   'Independently verified manifests are the lead no-rerun pass over copies at campaign checks/verify_lower_and_quantum.py v1.1.0; workers recorded --rerun-lean replays where present in their dirs.',
 ],
 'agent_notes': role_notes,
 'agent_rows': [agent_row(m['agent']) for m in roster['members']],
}
with open(os.path.join(ROOT, 'POD_REPORT.json'), 'w') as f:
    json.dump(report, f, indent=1)

md = []
md.append('# Pod 5 Round-1 report — Lean 4.32.2 O(M) bucket-checker certificates & exact rational Farkas verifier\n')
md.append('Campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough` · tree `tree-a7e8c2de89848c9d` · shared task `task-39`\n')
md.append('## Executive summary\n')
md.append('- **Roster:** exactly 24 agents (lead `qd-pod5` + 23 direct workers `qd-p5-w01..w23`), no backups.')
md.append('- **Artifacts:** %d/24 complete agent dirs, %d/24 strict v1.1.0 manifests verified (lead no-rerun pass), %d declarations with `#print axioms` (%d axiom-free), axiom union `{%s}`, %d compile errors, %d compile warnings.' % (complete_count, verified_count, decl_count, ax_free, ', '.join(ax_union), tot['compile_log_errors'], tot['compile_log_warnings']))
md.append('- **d5 M=367:** FULL kernel certificate, two independent methods (w02 bucket partition; w03 bitmask conflict balls; also included in lead master).')
md.append('- **d6 M=1120:** FULL kernel certificate (w04 trie; w05 independent alternative).')
md.append('- **d10 M=134705:** FULL kernel certificate by exact 5-rectangle decomposition in lead `Pod5LeadMaster.lean`; independent attempts w08/w09 recorded honestly.')
md.append('- **d8 M=12143 (bonus):** FULL kernel certificate via trie checker (w10), plus reusable certificate compiler.')
md.append('- **Rational Farkas/PSD verifier:** exact rational LDL^T/Cholesky/Gram PSD theorems, executable exact rational checker soundness, Farkas/SDP infeasibility semantics, Schur complements, Q(zeta7) arithmetic, POVM Gram checker, end-to-end Fraction reference + fixtures + Pod-1 export guide. No concrete Pod-1 dual or Pod-2 POVM was available for instantiation in Round 1.')
md.append('- **Honest scope:** all certified records are existing intermediate seeds below their baseline-beating thresholds; no certified-corridor move and no alpha*(C7⊠²) resolution is claimed.\n')
md.append('## Milestones\n')
for k, v in report['milestones'].items():
    md.append('### `%s` — %s\n' % (k, v['status']))
    if 'modules' in v: md.append('- Modules: ' + ', '.join('`%s`' % x for x in v['modules']))
    if 'methods' in v: md.append('- Methods: ' + '; '.join(v['methods']))
    if 'content' in v: md.append('- Content: ' + '; '.join(v['content']))
    if 'honest_scope' in v: md.append('- Honest scope: ' + v['honest_scope'])
    md.append('')
md.append('## Open items / blockers\n')
for x in report['open_items']:
    md.append('- ' + x)
md.append('')
md.append('## Agent summary\n')
md.append('| agent | primary module | decls | axiom-free | axioms | manifest verified | complete | role |')
md.append('|---|---|---:|---:|---|---|---|---|')
for name in [m['agent'] for m in roster['members']]:
    a = agents[name]
    md.append('| `%s` | `%s` | %d | %d | %s | %s | %s | %s |' % (
        name, a['primary_module'], a['declarations'], a['axiom_free'],
        ', '.join(a['axiom_union']) if a['axiom_union'] else 'none',
        a['manifest_ok'], all(a['required'].values()) and a['primary_exists'],
        role_notes.get(name, '').replace('|', '/')))
md.append('')
md.append('## Evidence files\n')
md.append('- `ROSTER.json` (headcount 24)')
md.append('- `LEAN_INVENTORY.json` / `LEAN_INVENTORY.md`')
md.append('- `tools/verify_all.json`, `tools/verify_all_stdout.txt` (lead strict verifier pass over all manifests)')
md.append('- `agents/<agent>/` for all 24 agents: primary `.lean`, `compile.log`, `axioms.log`, `exit_code.txt`, `lean_manifest.json`, `README.md`, `submission.json`, plus verifier receipts where recorded')
md.append('- `agents/qd-pod5/tools/`: `gen_d10_factors.py`, `d10_factors.json`, `gen_lead_master.py`, `build_deliverables.py`, `write_report.py`')
with open(os.path.join(ROOT, 'POD_REPORT.md'), 'w') as f:
    f.write('\n'.join(md))

readme = '''# Pod 5 Round-1 — Lean 4.32.2 O(M) bucket certificates & exact rational Farkas verifier

Campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough` · shared task `task-39` · tree `tree-a7e8c2de89848c9d`.

- 24/24 agents delivered (26 primary modules? no: 24 primary modules), strict v1.1.0 lean_module manifests verified.
- **FULL kernel certificates:** d5 M=367 (w02 bucket, w03 bitmask, lead included), d6 M=1120 (w04 trie, w05 alt), d10 M=134705 (lead 5-rectangle decomposition; w07 structure/rect-union; w08/w09 independent attempts), d8 M=12143 bonus (w10 trie).
- **Generic O(M) checker/theory:** w01, w06, w07, w11, w12.
- **Exact rational Farkas/PSD verifier interface:** w13–w23 (rational matrix algebra, LDL^T/Cholesky/Gram PSD, executable checkers, Farkas/SDP infeasibility, Schur complements, Q(zeta7), POVM Gram checker, end-to-end validation + Pod-1 export guide).
- Honest scope: all certified finite seeds are intermediate records below baseline-beating thresholds; no corridor move; no concrete Pod-1 dual / Pod-2 POVM was available to certify in Round 1.

See `POD_REPORT.md` / `POD_REPORT.json`, `LEAN_INVENTORY.md` / `.json`, `ROSTER.json`, and `agents/<name>/`.
'''
with open(os.path.join(ROOT, 'README.md'), 'w') as f:
    f.write(readme)
print('report written; complete=%d verified=%d decls=%d' % (complete_count, verified_count, decl_count))
