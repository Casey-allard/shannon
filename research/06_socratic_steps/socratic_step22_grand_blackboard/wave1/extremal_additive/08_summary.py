#!/usr/bin/env python3
"""Consolidate all seat numbers into SUMMARY.json (+ console table)."""
import json, math
import sp_common as C

S = C.SIT
r1 = json.load(open(S + '/01_sumproduct_result.json'))
r2 = json.load(open(S + '/02_structure_result.json'))
r4 = json.load(open(S + '/04_extra_probes_result.json'))
r6 = json.load(open(S + '/06_bombieri_result.json'))
r7 = json.load(open(S + '/07_oa_hadamard_result.json'))

out = {}
for dd in ['2','3','4','5']:
    a = r1[dd]
    z_sum = (a['sumset'] - a['rand_sumset_mean'])/a['rand_sumset_sd']
    z_prod = (a['prodset'] - a['rand_prodset_mean'])/a['rand_prodset_sd']
    expo = math.log(a['k'])/math.log(a['N'])
    out[dd] = dict(k=a['k'], N=a['N'], sumset=a['sumset'], prodset=a['prodset'],
                   sumset_over_N=round(a['sumset']/a['N'],4), prodset_over_N=round(a['prodset']/a['N'],4),
                   rand_sumset=a['rand_sumset_mean'], rand_sumset_sd=a['rand_sumset_sd'], z_sum=round(z_sum,1),
                   rand_prodset=a['rand_prodset_mean'], rand_prodset_sd=a['rand_prodset_sd'], z_prod=round(z_prod,1),
                   Eplus_norm=round(a['Eplus_norm'],2), rand_Eplus_norm=round(a['rand_Eplus_norm_mean'],2),
                   Etimes_norm=round(a['Etimes_norm'],2), rand_Etimes_norm=round(a['rand_Etimes_norm_mean'],2),
                   eta_total=round(-math.log(a['Eplus']/a['k']**3)/math.log(7),3),
                   log_N_k=round(expo,4), sumprod_eps_needed=round(1/expo-1,3),
                   S3=r4[dd]['S3'], P3=r4[dd]['P3'],
                   max_hyperplane_frac=None)
# hyperplane from console: hard-code? re-read if saved; else leave
out['calibration'] = dict(theta=3.3176672073940954, theta_pow={2:11.006915699,3:36.517283269},
                          bombieri=r6, oa=r7['OA_witnesses'])
json.dump(out, open(S + '/SUMMARY.json','w'), indent=1)
for dd in ['2','3','4','5']: print(dd, json.dumps(out[dd]))
