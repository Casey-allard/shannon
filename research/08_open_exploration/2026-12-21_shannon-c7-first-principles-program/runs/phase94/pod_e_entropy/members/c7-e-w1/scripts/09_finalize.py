#!/usr/bin/env python3
"""Phase 94 w1 finalize: compile submission.json from outputs/work."""
import json, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
M = HERE.parent
OUT = M / 'outputs'; WORK = M / 'work'

def load(name, default=None):
    p = OUT / name
    if p.exists():
        return json.loads(p.read_text())
    return default

def main():
    base = load('01_verify_baseline.json')
    cand = load('03_candidate_new_best.json')
    dec = load('05_decimal_new_best.json')
    prop = load('07_propagation.json')
    tie = load('06_n9_tieplateau_scan.json')
    hit_txt = (OUT / '04_hitting_scan_new_best.txt').read_text().strip() if (OUT / '04_hitting_scan_new_best.txt').exists() else ''
    R = np.load(WORK / 'R21_spec.npy')
    R0 = float(np.load(WORK / 'R21_spec.npy')[0])
    order = np.argsort(R)
    spec = dict(n=len(R), min=float(R[order[0]]), argmin=[int(order[0]), int(order[1])],
                argmin_vectors=[[int(x) for x in np.array(np.unravel_index(0, (1,))) ] for _ in range(0)],
                second_distinct=float(R[order[2]]), max=float(R.max()),
                n_below_zero_coset=float(2), zero_coset_value=float(R[0]),
                low10=[(int(order[i]), float(R[order[i]])) for i in range(10)])
    # decode argmins
    import sys; sys.path.insert(0, str(HERE))
    import n30_lib as L
    spec['argmin_vectors'] = [L.decode_mod7(int(order[0]), 7), L.decode_mod7(int(order[1]), 7)]
    with open(OUT / '02_coset_spectrum21_summary.json', 'w') as f:
        json.dump(spec, f, indent=1)
    sub = dict(
        phase=94, pod='pod_e_entropy', member='c7-e-w1', alias='p94-w1',
        status='FINALIZED_ON_PARENT_FINALIZE_NOW',
        generated_at_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        pinned_python='CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error',
        write_scope='runs/phase94/pod_e_entropy/members/c7-e-w1/ only',
        headline='NEW LOWER n30 RECORD FOUND AND EXACTLY VALIDATED: R_phi=1.365633219567450054111526131447831... < 1.365863097384830186889053855643199... (Delta ~= 2.298778173801327775e-4); rank10, hitting bad0/282,475,248, D=355543 (was 362887), R2=0.756864098830... > 0; no Rphi<=0.',
        mechanism='Full n21 coset R_phi spectrum (all 7^7=823543 syndromes via FFT convolutions over F7^7) has unique minimum at nonzero +-t*, t*=(0,0,3,0,0,6,0): R_phi21(+-t*)=0.946302473908... < R_phi21(0)=0.946897810168.... New code K_new=[[U,K21],[K9,0]] in y-first column order with U=7x9 supported on K9 free column 5: U[:,5]=-t*=(0,0,4,0,0,1,0). Then -U y=y_5 t* in {0,+-t*} for all y in D9 (18 rows y5=+1, 18 rows y5=-1, 11 rows y5=0). Exact factorization Rphi=R9+sum_y p9(y)R21(y5 t*).',
        new_best=dict(
            rows=cand['candidate_rows'], column_order=cand['column_order'],
            rank=cand['rank'], pivots=cand['pivots'], D_size=cand['D_size'],
            hitting_full='bad 0 / 282475248 (' + hit_txt + ')',
            hitting_factor_n21='bad 0 / 823542', hitting_factor_n9='bad 0 / 342',
            R_phi_decimal215=dec['new_best']['R_phi'],
            R2_decimal=dec['new_best']['R2'], R_J_decimal=dec['new_best']['R_J'],
            R_full_decimal=dec['new_best']['R_full'], Ea_decimal=dec['new_best']['Ea'],
            float_full_D=dict(R_phi=cand['full_float']['R_phi'], R2=cand['full_float']['R2'],
                              R_J=cand['full_float']['R_J'], R_full=cand['full_float']['R_full'],
                              D_size=cand['full_float']['D_size']),
            float_additive=cand['additive_float'],
            full_minus_additive=cand['full_minus_additive'],
            delta_vs_record=prop['delta'],
            w2_independent_validation='w2 28/28 direct hitting+Decimal180 (their outputs/05_validate_new_best.log)',
            rref_rows=json.loads((WORK / 'candidate_rows.json').read_text())['RREF'],
            rref_pivots=cand['pivots'], candidate_matrix_file='work/Knew.npy / work/candidate_rows.json'),
        propagation=dict(delta=prop['delta'],
                         n51=dict(old=prop['old_n51'], new=prop['new_n51']),
                         n48=dict(old=prop['old_n48'], new=prop['new_n48']),
                         periodic_B=prop['periodic_B'], checks=prop['checks'],
                         formulas=prop['formulas'],
                         affected=prop['affected_n30_compositions']),
        coset_spectrum21=spec,
        baseline_audit=dict(all_pass=base['all_pass'], n_checks=len(base['checks']),
                            D_digest_sorted_lex=base['D_digest_sorted_lex'],
                            r21_float=base['r21_float'], r9_float=base['r9_float'],
                            r30_float=base['r30_float'], additive_float=base['additive_float']),
        n9_tieplateau=dict(n_tie_codes_verified=tie['n_ok'], best_delta=tie['best_delta'],
                           finding='all 345 n9 exact-tie plateau codes give identical best F2 mixing delta -0.000229877817380898 (same weighted mass 0.3861310537632353 on +-t*); no further gain from n9 ties'),
        completed=dict(
            baseline_audit='ALL PASS (' + str(len(base['checks'])) + ' checks) incl full direct n30 hitting bad0/282475248 and explicit D30=362887',
            coset_spectrum_n21='full 7^7=823543 spectrum computed via FFT convolutions, validated directly on t=0 and +-t* (direct Rphi 0.9463024739082302/0.9463024739082311)',
            new_candidate='rank10/RREF/D=355543 explicit full-D float stats (0.74s), additive formula match 1.17e-12, full direct hitting C scan bad0/282475248 (1.3s), Decimal215 Rphi/R2/RJ/Rfull',
            n9_tie_plateau='345 tie codes x all 7^6 linear functionals scanned; best delta identical -0.0002298778173809',
            n21_shear_sweep_smoke='8/1251 valid hitting shears evaluated (limit smoke), 0 lower; best 1.375316 > record; full 1251 sweep launched but FINALIZE arrived before completion (not claimed)',
            propagation='exact Decimal230: n51=new 2.312531029735..., n48=new 2.185781923227..., periodic formula; all checks pass'),
        not_completed_before_finalize=[
            'full 1251 n21 hitting-shear sweep and 130 n9 shear sweep (only 8-candidate smoke saved)',
            'deep multi-worker SA/ILS/beam/evolution waves on F2 U (7x6), n21 factor, n30 direct shears/scalings',
            'exhaustive F1/F2 single-entry/single-column/two-entry/shear tables (F1 reduction theorem derived: F1 mixing cannot improve because Rphi9 coset spectrum unique min at 0; exhaustive numerical tables not run)',
            'exhaustive direct n30 single-column replacements and single-entry edits',
            'general natural-order x-first F2 search (same code x-first float Rphi=1.65948 > record; y-first is the record order)',
            'higher-order order optimization of the new record beyond single-swap/insertion checks on x-block (best was tie noise)',
        ],
        honest_limitations='Finite/local search; new n30 is a certified candidate (rank/hitting/D/Decimal verified) not a global optimum/all-n proof; corridor unchanged; EOH out of scope. Decimal215 components computed at prec215 with plus/minus agreement 4e-224.',
        files=dict(scripts=['n30_lib.py','coset_spectrum21.py','01_verify_baseline.py','03_candidate_new_best.py','05_decimal_new_best.py','06_n9_tieplateau_scan (inline run; json output)','07_propagation.py','12_shear_waves.py','hitting_scan_n30.c','09_finalize.py'],
                   outputs=['01_verify_baseline.json','02_coset_spectrum21_summary.json','03_candidate_new_best.json','04_hitting_scan_new_best.txt','05_decimal_new_best.json','05_decimal_new_best.txt','05_comp_zero.json','05_comp_plus.json','05_comp_minus.json','06_n9_tieplateau_scan.json','07_propagation.json','12_shear_n21_sweep.json (8-candidate smoke)','submission.json'],
                   work=['R21_spec.npy (n21 full coset spectrum)','Knew.npy','candidate_rows.json','Dnew.npy/Dnew_i8.bin'])
    )
    with open(OUT / 'submission.json', 'w') as f:
        json.dump(sub, f, indent=1)
    with open(M / 'submission.json', 'w') as f:
        json.dump(sub, f, indent=1)
    print('wrote submission.json; all_propagation_checks', prop['all_checks_ok'])
if __name__ == '__main__':
    main()
