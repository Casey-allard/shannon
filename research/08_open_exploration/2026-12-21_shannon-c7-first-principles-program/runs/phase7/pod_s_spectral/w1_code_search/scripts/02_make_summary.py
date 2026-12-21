"""02_make_summary.py -- aggregate phase7 code-search output."""
import json, os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
with open(os.path.join(OUT,'01_code_search.json')) as f: d=json.load(f)
summary={
 "worker":"c7-s-w1","phase":"phase7","topic":"weak-TRMI at u1 / hit-property linear codes over F7",
 "theorem":d['rate_bound_theorem'],
 "direct_sum_codes":d['direct_sum_codes'],
 "weak_TRMI_corollary":d['weak_TRMI_corollary'],
 "verdict":"No hit-property code has rate >1/3 (Alon-Furedi); direct sums attain 1/3. Uniform-code u1 minimizers hence have R>=0.08172655709>1/16, so cannot refute weak TRMI(beta) for beta<=1/16 and no ratio->0. RENYI/TRMI(1/8) at n=3 direct hyperplane is already refuted (ratio 0.09341109195<1/8, Phase6). Non-uniform u1 faces and s>u1 global-min search not completed in wrap; open.",
 "files":["README.md","submission.md","scripts/01_code_search.py","scripts/02_make_summary.py","outputs/01_code_search.json","outputs/summary.json"],
}
with open(os.path.join(OUT,'summary.json'),'w') as f: json.dump(summary,f,indent=1)
print('wrote',os.path.join(OUT,'summary.json'))
