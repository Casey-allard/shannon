#!/usr/bin/env python3
"""Build Round-2 POD_REPORT.json for pod4_vq_certification from member submissions + lead synthesis."""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
AG = os.path.join(HERE, 'agents')

def verdict_text(d):
    if not isinstance(d, dict):
        return ''
    v = d.get('verdict') or d.get('honest_verdict') or d.get('status') or ''
    if isinstance(v, dict):
        v = v.get('headline') or v.get('status') or json.dumps(v)[:240]
    return str(v)[:500]

agents = []
for d in sorted(os.listdir(AG)):
    if not (d.startswith('qd-p4-') or d == 'qd-pod4'):
        continue
    p = os.path.join(AG, d, 'submission.json')
    s = None
    if os.path.exists(p):
        with open(p) as fh:
            s = json.load(fh)
    agents.append({'agent': d, 'dir': 'agents/' + d, 'has_submission': s is not None,
                   'has_readme': os.path.exists(os.path.join(AG, d, 'README.md')),
                   'verdict': verdict_text(s)})

with open(os.path.join(HERE, 'ROSTER.json')) as fh:
    roster = json.load(fh)

report = {
    'pod': 'pod4_vq_certification',
    'campaign': '2026-12-21_144agent-quantum-decision-and-d10-breakthrough',
    'round': 2,
    'lead': 'qd-pod4',
    'reallocation': 'R2-4 task-44: redirect Pod4 to independent V_Q certificate/model audit',
    'timeline': {'tree': 'tree-a7e8c2de89848c9d', 'task': 'task-44', 'root_tasks': ['qd-pod4', 'qd-reallocate']},
    'headcount': 24,
    'worker_count': 23,
    'roster_file': 'ROSTER.json',
    'status': 'complete_honest_negative_no_certificate',
    'corridor': {'upper': 3.3176672073940954, 'lower_certified': 3.2588407547461085, 'moved': False,
                 'certificate_obtained': False, 'alpha_star_bracket': '10 <= alpha*(C7^2) <= 11 (open)'},
    'headline': ('NO CERTIFICATE obtained. The intended V_Q Gram localizer K_V>=0 is mathematically valid, and the '
                 'corrected Pod1 export (16:23:35Z, manifest ab7f1a54..., interface 6b2f83ff...) is structurally consistent '
                 'and hash-verified. A CRITICAL sign erratum was found and fixed: the initial 16:11:21Z export stored the '
                 '13,552 VQ PSD rows as +R instead of -R, so the conic slack b-Ax=-svec(K_V(x)) enforced the invalid '
                 'K_V(x)<=0 (NSD); the same bug was in Round-1 scs_vq_probe.py, whose p=1.697e-4 is WITHDRAWN. After the '
                 '-R re-export, corrected-sign diagnostics sit near p~1/49=0.020408 (not 1.7e-4): w06 single-block '
                 'CLARABEL AlmostSolved p=0.0204077; w12 SCS p=0.0204101; w07 SCS p=0.0204030; w16 CVXPY-SCS p=0.0204081; '
                 'qd-pod2 SCS p=0.0204083. No corrected-sign primal/dual or exact rational/interval certificate exists; '
                 'no m=11 exclusion signal. alpha*(C7^2) in {10,11} remains open; corridor unchanged.'),
    'critical_erratum': {
        'what': 'Initial Pod1 VQ export (exported_utc 2026-12-21T16:11:21Z, manifest bcc79eda.../interface 43a84a35...) stored VQ PSD rows 19496:33048 as +Rstack (R x = svec(K_V(x))) instead of -Rstack; old 22 blocks used A=-R. With A x + s = b, s in K, the VQ slack was s = -R x = -svec(K_V(x)), enforcing K_V(x) <= 0 (NSD) instead of the valid K_V(x) >= 0.',
        'detected_by': ['qd-p4-w12', 'qd-p4-w08', 'qd-pod4 lead', 'qd-pod2', 'qd-p4-w20', 'qd-p4-w21'],
        'consequences': 'Round-1 scs_vq_probe.py stacked +R with b=0 and its p=1.697e-4 / "120x drop" is WITHDRAWN; pre-fix solve/dual artifacts are not evidence for the valid V_Q model. At the Round-1 SCS candidate K_V min/max eig = -0.0426222975 / +2.6737433901, so the pre-fix exported slack min eig = -2.673743.',
        'fix': 'Pod1 re-exported at 2026-12-21T16:23:35Z with A_vq = -Rstack exactly in full/reduced rowmajor/colmajor; manifest ab7f1a54...; interface updated (final sha 6b2f83ff...). Lead verified export_equals_minus_R=true, max|tail+R|=1400.82, max|tail-R|=0.0; VQ_blocks_rowmajor.npz remains raw +R coefficient blocks (unchanged, b05bd57f...).',
        'superseded_hashes': {'VQ_full_Apsd_rowmajor': 'd31132f7...', 'VQ_full_Apsd_colmajor': 'e856cdd3...', 'VQ_red4208_Apsd_rowmajor': 'df0cd59a...', 'VQ_red4208_Apsd_colmajor': 'ff7e1246...', 'manifest': 'bcc79eda...', 'interface': '43a84a35...'},
        'corrected_hashes': {'VQ_full_Apsd_rowmajor': '51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad', 'VQ_full_Apsd_colmajor': 'cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9', 'VQ_red4208_Apsd_rowmajor': '3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457', 'VQ_red4208_Apsd_colmajor': '5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724', 'manifest': 'ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a', 'interface_final': '6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef'},
        'residual_minor': 'w01: interface header still prints Generated 16:11:21Z vs manifest 16:23:35Z (minor); w01 48/49 checks pass. w18 confirms 21/21 final interface hash rows resolve.'
    },
    'model_validity': {
        'verdict': 'INTENDED K_V>=0 VALID; corrected export valid and structurally consistent; pre-fix export invalid (fixed)',
        'definition': 'W=span{1} u {A_{j,x}} dim 540 (m=11,N=49); B_i(Q0)=sum_{u in Q0} A_i^u; V_Q=sum_i B_i(Q0); K_V=[[L_H2,L_HVQ],[L_VQH,L_VQ2]] = Hilbert-Schmidt Gram matrix of {H w, V_Q w}; valid for every protocol from H,V_Q self-adjoint and tau positive tracial (no V_Q<=H, no commutation, no H=I/d).',
        'operator_facts': ['B_i(Q0)>=0, B_i(Q0)<=H', 'B_i(Q0) B_j(Q0)=0 for i!=j (clique confusability)', 'V_Q^2 = sum_i B_i(Q0)^2', 'L_{V_Q^2} bottom-right block of K_V; L_{(H-V_Q)^2}=[I,-I]K_V[I;-I]^T compression', 'V_Q<=H FALSE: exact m=2,d=2 protocol has H-V_Q det -3/16, eigen -1/4; L_{R_Q} min eig -0.04565 INVALID and not imposed', 'K_V not implied by ten K_i: sum_i K_i = [[m L_H2, L_HVQ],[L_VQH,L_VQ2]]; Schur complement m-times weaker'],
        'pre_fix_invalidity': 'VQ rows +R enforced K_V<=0; fixed to -R at 16:23:35Z.',
        'documentation_erratum_w02': 'Interface §2 claim "L_{V_Q^2} is also m x old block AA" is blockwise FALSE in the fixed H0-reduced basis: old K_0 AA times 11 differs from AA_V by 20.0%-46.6% relative max-norm across all 10 blocks (abs max 120). True statement: L_{V_Q^2}=sum_i L_{A_i(Q0)^2}; only L_{H^2} is blockwise identical to old HH. Exported VQ AA blocks match the true operator sum (w02 rebuild).',
        'naming_hazard': 'Prior DEFINITIONS.md B_i(Q)=H-A_i(Q) vs Round-2 interface B_i(Q0)=sum_{u in Q0} A_i^u; must not mix (w13/w20).'
    },
    'structure_audit': {
        'n_vars': 4957, 'var_layout': 'old 0..391, X 392..411, E 412..1874, T 1875..4956',
        'psd_blocks': 32, 'psd_dims_old': [42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48],
        'psd_dims_vq': [84,40,24,12,48,24,48,24,96,48],
        'psd_rows': 33048, 'psd_rows_old': 19496, 'psd_rows_vq': 13552,
        'Apsd_rowmajor_nnz': 3463538, 'Apsd_old_nnz': 268671, 'Apsd_vq_nnz': 3194867,
        'Aeq793_rank': 749, 'Aeq749_rank': 749, 'Aineq44_rank': 21, 'Aineq44_aug_rank': 22,
        'T_shape': [4957, 4208], 'T_nnz': 18745, 'T_exact_integer_denominators': [1,2,4,8], 'Aeq793_T_residual': 0.0,
        'reduced_Apsd_nnz_each': 6811320, 'reduced_Aineq_nnz': 202,
        'b_psd_nonzero_rows': [3444], 'b_psd_values': [1.0], 'b_ineq_nonzero_rows': [1], 'b_ineq_values': [1.0], 'q_nonzero': [0], 'q_values': [-1.0],
        'svec': 'rowmajor upper-triangle sqrt2 realified [[Re,-Im],[Im,Re]] for SCS; colmajor (outer j, inner i<=j) for CLARABEL PSDTriangleConeT; A_col=A_row[perm] exact full+reduced; perm bijection 33048, 32868 rows move, 180 fixed',
        'sign_convention': 'PSD rows A=-R with R x = svec(B(x)); slack b-Ax=+svec(B(x)); nonneg rows A_ineq x + s <= b_ineq; b_ineq row1: 49p<=1',
        'independent_rebuilds': 'w02 independent-from-definitions rebuild matches Pod1 VQ blocks max abs diff 4.019e-14 over 67,194,864 entries (0 >1e-6); w04 independent rebuild old+(-R) rowmajor diff nnz 0; w16 same; w05 baseline B749 + 10 VQ blocks only, 96/96 checks.'
    },
    'exact_reduction': {
        'w11': 'equality elimination 4957->4208 vars (749 independent from 793; 44 redundant augmented rows); inequalities 44 -> 19 essential / 25 implied modulo equalities (RHS-compatible nonneg LP witnesses); common-kernel facial reduction removes 61 real dims (53 base + 8 VQ: VQ:A1_triv 4, VQ:A1_std 4), dims 1219->1158, rows 33048->30517 (base 17449, VQ 13068, max residual 1.4e-8); native complex Hermitian cones cut PSD rows 33048->17494 (-47.1%), after facial 30517->16219; Aut=392; S11xAut=15,647,385,600; H0=29,030,400; D4 ordered-pair orbits 325; H0 site-pair index 1625.',
        'w05': 'cleaned raw->clean: A 19593x4957, stored nnz 749,500, explicit zeros 479,623, true nnz 269,877; 552 forced-zero variables are 552 unit equality rows (X=3,E=177,T=372), Aord_clean has 0 all-zero columns; old53 rank 27; old53+552=579; E_aug_core_778 rank 746; Aeq749 rank 749; nullities 4930->4378->4211->4208; 44 ineq rank 21/aug 22, only exact duplicate pair (3,4); after T rows 7,11,23 zero.',
        'w03': 'realified-Hermitian row structure checked; duplicate rows bitwise exact; B-antisymmetry <=2.01e-14; 8112 unique rows, 5440 duplicates-beyond-first, 3481 groups, 1767 exact-zero rows; at Round-1 SCS candidate union reduced min eig -0.04262229752573979 vs direct 1080x1080 -0.042622297477293514 (diff 4.845e-11 abs; float32 quantization; interface claimed exact match to last digit is too strong).'
    },
    'corrected_sign_diagnostics': {
        'note': 'All diagnostics, NOT certificates; none reaches a valid primal/dual certificate or exclusion.',
        'w06_single_VQ_A1triv_block_CLARABEL': 'AlmostSolved, 6 iters, 27.86s, p=0.020407717656, dual -0.020408323531, eq res 6.91e-10, ineq viol 0, PSD min +2.588e-6 (s) / -2.692e-7 (b-Ax); omits 31/32 PSD blocks -> not decisive.',
        'w06_full_clarabel': 'corrected export COLUMN-major, chordal 88 PSD cones, 10,131 vars, 35,239 constraints, 791,217 nnz after 1e-12 cleanup; zero iterations before manual stop ~278 s; no status/residuals.',
        'w07_SCS_corrected': '196 iters / 151.9s inaccurate/time-limited: p=0.0204030169, dual bTy=0.0206657>0, eq 6.3e-8, ineq -1.7e-7, PSD min eig -2.124e-4; no Farkas/infeasibility signal.',
        'w08_CLARABEL_corrected': 'setup+chordal decomposition complete (88 cones, 9381 vars, 34489 constraints, nnz 6,821,868); zero iterations logged before 150s timeout; no status.',
        'w12_SCS_corrected': '401 iters / 215.8s inaccurate/time-limited: p=0.020410126172, dual -0.020414469434, eq 3.7e-8, ineq viol 9.6e-5, overall PSD slack min -9.67e-5 (old:E_triv); VQ blocks valid orientation: block eigs min >= -2.685e-10, max +2.48194 (lead inspected post JSON). NOTE: w23 snapshot claimed w12 double-flipped; final w12 post file contradicts that (VQ eigs positive).',
        'w16_CVXPY_SCS_corrected': 'optimal_inaccurate, 301 iters, p=0.020408117756 (~1/49 cap), min PSD eig -1.324e-4 (old:E_triv), eq 1.186e-7, ineq 1.397e-7; HiGHS diagonal LP optimal p=1/49=0.020408163265, zero residuals, 0.59s.',
        'qd_pod2_independent_SCS': '240s/405 iters p=0.020408282 (pres 9.72e-5, dres 1.07e-3, min PSD eig -1.18e-4 old:E_triv; VQ worst -1.06e-6).'
    },
    'certificate_status': {
        'rational_farkas': 'NONE', 'interval_certificate': 'NONE', 'npa_degree4': 'NONE', 'lean_module': 'NONE',
        'exact_rational_export': 'VQ_exact_rational_* ABSENT/PENDING; real blocks are float32/float64 algebraic images (sqrt2,sqrt10); 2,695,369 float32 underflow entries <1e-12 (w06). Exact rational/integer isotypic export required before any exact Farkas certificate (interface §6).',
        'legacy_near_dual': 'w07 legacy y: bTy=+8.491e-5>0 (not Farkas even on wrong sign), stationarity 9.786e-11 only on superseded +R matrix; on corrected model residual 877.286 -> invalid. Exact dyadic rationalization fails exact stationarity. Discarded.',
        'verifier_tools': 'checks/verify_rational_farkas.py v1.0.1 sha 37bf62ac..., selftest 47/47; w19 42/42 roundtrip cases; w14 synthetic accepted exclusion + feasibility prototypes; w15 accepted feasibility manifest only for scalar row1 49p<=1 slice (sha 44dbf892...), explicitly NOT a VQ certificate. Full 32-block dense rational parse cost L*64,877 cells (48.6M at L=749 -> 2.2B at L~33,885); sparse/streaming or reduced/split needed.'
    },
    'pod5_pod2_handoff': {
        'to_pod5': 'Nothing to kernel-certify yet. On any rational dual: wrap rational_farkas exclusion_certificate with psd_factors weights/vectors, y/map/reduced_y, claimed_dual_objective<0, reconstruction system/blocks/equations sha256 bound to CORRECTED-sign hashes; run verify_rational_farkas.py + Pod5 PSD/Cholesky/Farkas modules; Lean kernel proof then binds only supplied rational system (model-to-C7^2 binding via interface/hashes).',
        'to_pod2': 'Continue independent corrected-sign solve (COLUMN-major CLARABEL), evaluate K_V>=0 on m=11 POVM candidates, confirm no R_Q>=0 constraint; no m=11 code (Round-1 best residual 1.6388e-6).'
    },
    'errata_and_notes': [
        'CRITICAL sign erratum (+R pre-fix -> invalid K_V<=0) fixed by Pod1 re-export 16:23:35Z (-R); Round-1 scs_vq_probe p=1.697e-4 WITHDRAWN.',
        'w02 documentation erratum: L_{V_Q^2} is NOT blockwise m*old AA; true L_{V_Q^2}=sum_i L_{A_i(Q0)^2}; exported blocks match true sum.',
        'Naming hazard: prior B_i(Q)=H-A_i(Q) vs Round-2 B_i(Q0)=sum_{u in Q0} A_i^u.',
        'w01 minor: interface header timestamp still says Generated 16:11:21Z though updated; 48/49 checks pass; only minor failure.',
        'w03: interface claim union vs direct min eig exact match too strong (diff 4.845e-11 abs, float32 R quantization); consistent, no sign/scale/perm error.',
        'w23 snapshot (11:31 ET) predates final corrected-sign results; its "w12 double-flipped" note is contradicted by w12 final post JSON (VQ block eigs positive); its "no corrected-sign result" is superseded by w06/w07/w12/w16/qd-pod2 diagnostics listed above.',
        'w05: 552 forced-zero variables are forced by 552 valid unit equality rows, NOT zero columns of Aord_clean.',
        'w14: float32 underflow/denormal entries exist in real VQ blocks; not exact-rational certified; exact export pending.',
        'w11: facial reduction numerical kernels residual <=1.4e-8; native complex Hermitian cone reformulation rows 33048->17494.'
    ],
    'pod1_wrap_addendum': {
        'reported_by': 'qd-pod1 R2 wrap status',
        'interface_final_sha256': '49f5f472cfcd05d90ec81620697d4314047a6ac400bc7ba13b00c21a2912ae70',
        'interface_changes': 'doc corrections from w01 + manifest note (21 files) + §8 M3 addendum; corrected VQ model hashes unchanged (rowmajor 51caee1a..., colmajor cd68fa43..., red rowmajor 3d1a3a2d..., red colmajor 5fcc30dc..., manifest ab7f1a54...)',
        'new_M3_localizer': 'M3 = Gram{H w, B0(Q0) w, V_Q w} built by Pod1; valid stronger localizer; 10 blocks dims [126,60,36,18,72,36,72,36,144,72], 30,324 svec rows; file VQM3_full_A_M3_rowmajor.npz sha fef0d53f6f6e33d40834bdd2fae7b0c8acb12d426e4d97dbe0886151708d70f6; manifest VQM3_MODEL_SHA256.json sha cb0112c16bb5cbb930ace2a0b742d8ade1c6b94c5fc7e7404a65589581ead52f',
        'M3_probe': 'at corrected VQ SCS point K0/KV PSD but M3 violated up to -2.48e-4 (8/10 blocks) -> stronger valid constraint for Round 3 / independent test; NO M3 SDP solve run by Pod1 (wrap-up)',
        'VQ_corrected_SCS': 'Pod1 corrected-sign SCS on VQ model p=0.02040740 (dual +0.02040739) => VQ alone numerically feasible at ~1/49, no exclusion; pre-errata runs withdrawn',
        'note': 'Not audited by Pod4 (arrived post-wrap); recorded for Round 3 / independent M3 test. VQ model hashes unchanged so Pod4 Round-2 audit remains valid for the VQ model.'
    },
    'agents': agents,
    'all_members_have_submission': all(a['has_submission'] for a in agents),
    'all_members_have_readme': all(a['has_readme'] for a in agents),
}
with open(os.path.join(HERE, 'POD_REPORT.json'), 'w') as fh:
    json.dump(report, fh, indent=2)
print('wrote round2 POD_REPORT.json; agents=', len(agents), 'subs=', sum(a['has_submission'] for a in agents), 'readmes=', sum(a['has_readme'] for a in agents))
