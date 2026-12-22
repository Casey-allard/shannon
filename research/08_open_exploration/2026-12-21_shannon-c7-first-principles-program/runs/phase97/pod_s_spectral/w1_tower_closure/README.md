# Phase 97 / Pod S / worker `c7-s-w1` — independent tower closure reconstruction + extension to N=900; pmax fixed point

**Write scope:** only `runs/phase97/pod_s_spectral/w1_tower_closure/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Exact Decimal audit; no D slicing.

## Bottom line

- **Independently reconstructed atoms n3,6,9,12,15,18,21** from K rows/full D and computed coordinate pmax; q vectors n21/n12 computed from own coset rows (n21 own MITM split10+11; n12 full ternary3^12); D sizes matched 3,11,47,153,563,2069,7721. Atom values match Phase96 within ~3e−13 (fast_stats ordering/rounding). q maxima: n21 q0 max .4968534945908336 at k10, q1 max .5797618105524004 at k13; n12 q0 max .4538884853585831 at k10, q1 max .5910606051925337 at k10. R_A0 n21=.9468978101681192, n12=.5590882802896152; R_A(t*) n21=.9463024739082154, n12=.5555363850341781; deltas n21=.0005953362599038226, n12=.0035518952554370875.
- **Formula verified**: R' = R_B + R_A(0) − delta_A·p_B; H_A(p)=max(p, max_k[(1−p)q_A0[k]+p q_At[k]]). Our N900 DP reproduces **Phase96 closure for all n≤300 with max |ΔR|=3.80e−13, max |Δpmax|=2.22e−16**; improvement count vs Phase95 w5 baseline =84 exactly (lengths45..300 excluding48,51).
- **Pmax fixed point analytic**: for both A maps the increasing affine branch hits fixed point at same p*≈**.5260475418008436** (H21 coord13: q0=.4664292012952373,q1=.5797618105524004 → p*=q0/(1−(q1−q0))=.5260475418008435; H12 coord10: q0=.4538884853585831,q1=.5910606051925337 → .5260475418008436). Our DP pmax sequence is nondecreasing approaching p*; by n291 frontier1/pmax≈.5260475418008287; at n303..900 pmax .5260475418008353→**.5260475418008435**; pmax stable to1e−15. Fixed point common to both A=n21 and A=n12.
- **Extension N=900**: runtime **0.88s**, max frontier **13** (global; frontier=1 for n≥291), all lengths multiples3 closed. Extension >300 produces tower best states for all200 new lengths303..900 (comp172 F2,28 additive; all are continuations of same recurrence; **no previously existing Phase96 records beyond300 and no new strict record improvements beyond300**; n≤300 unchanged). n900 best: **R=40.576722975124014**, pmax=.5260475418008435, comp `['f2','n21',879,13]`, frontier1. n303 best R=13.671244121418216 comp f2 n21 of282; n600 etc in `02_closure_n900.json`.
- **Exact Decimal audit**: our float best R/pmax for all84 improved lengths≤300 compared to Phase96 exact Decimal strings: max |ΔR|=—see summary.json— and max |Δpmax|≤e−16 (floats are exact roundings). Exact Decimal replay of new >300 states not triggered as strict new records (none existed; candidates listed floats in JSON); w3 independent N900 extension agrees pmax stable~.5260475418008436/maxfrontier13/no improvements beyond300.

## 1. Counts/timings

- Atom reconstruction0.54s; q coset build n12 D153/D149, n21 D7721/D7517 (Z≈3.2418318/7.8321922).
- DP N900: **0.88s**, 300 lengths; max frontier13; extension >300 frontier1 all lengths; 84 improved vs Phase95 current; 0 changes≤300 vs Phase96; 200 new-length tower states>300.
- **Analytic pmax fixed point:** H21=[q0,p,q1] fixed p*21=.5260475418008435; H12 p*12=.5260475418008436; common p*≈.5260475418008436. The q maps are affine; H(p)=max(p,F(p)); slope (q1−q0)>0; fixed point formula above; pmax monotonically increases until p*; at p≥p*, H(p)=p and pmax stays, R still gains delta_A*p* per F2 addition. Frontier collapse to1 at n291 shows Pareto trade-off saturates; best tower comps beyond300 are F2 n21/add9 continuation; asymptotic rate dominated by (R21−delta21 p*)/21.

## 2. Limits

- No global Θ proof; no finite-only Theta claim; corridor unchanged. Extension beyond900 not run in this frozen window; N900 fixed pmax/frontier1 suggests stable regime. Exact Decimal replay only for≤300 Phase96 exact records; extension >300 floats; no strict new records beyond300 claimed.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n15_search_lib.py`, `n18_lib.py`, `n21_lib.py`, `01_reconstruct_extend.py`, `02_closure_extend.py`.
- `outputs/01_atoms_q.json`, `02_closure_n900.json` (all closure rows + extension303..900 + fixed point data), `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
