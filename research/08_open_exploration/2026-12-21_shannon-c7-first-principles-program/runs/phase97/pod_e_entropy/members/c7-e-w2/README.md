# p97-w2 — independent extension, exact records, asymptotics, alternate-coset/multi-column bounds

**Member:** c7-e-w2 (Pod E, Phase 97). **Status:** FINALIZED.
All writes are inside this member directory. Pinned Python:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Corridor unchanged; no unconditional Theta claim; EOH out of scope.**

## 1. Independent exact closure beyond N=300

I reimplemented the F2+additive Pareto recurrence from scratch (`scripts/lib97.py`,
`scripts/01_dp_extend.py`), using only read-only Phase95 atoms/coset data and fresh
Decimal trie recomputation.  States are Pareto pairs `(R_phi, pmax)`; operations
are additive `R=R1+R2, p=max(p1,p2)` and single-column hitting F2
`R'=R_B+R_A(0)-delta_A p_B`, `p'=H_A(p_B)` with `A in {n21,n12}`.

* **Validation against Phase96 w1** (`N<=300`): best `R_phi` matches w1's
  `05_nested_closure.json` **bit-for-bit for all 100 lengths** (`max|dR|=0`,
  `max|dpmax|=1.1e-16`).  Fresh exact Decimal replay matches all 84 w1 exact
  receipts to `<2.1e-116` (`03_exact_records.json`).
* **Extended to N=9999** (all multiples of 3, 3333 records).  Frontier size is 1
  for every n>=282; runtime 3.5 s.
* **Decision robustness**: `tol=1e-13` vs `tol=0` Pareto pruning gives identical
  best R for every n<=3000 (`01b_checks.json`).  At N=9999 the smallest gap
  between best and second-best candidate R for n>300 is `7.43425e-05` (n=5697),
  far above float rounding `~1e-12`; hence float ordering of the DP decisions is
  exact-arithmetic stable.  Exact-vs-float best R differs at most `3.64e-12` at
  n=9999 (accumulated float rounding only).
* **New records for every n=303..9999 (3233 lengths)**: every one is strictly
  below the additive-only closure of the Phase96 corpus (natural beyond-300
  baseline): min improvement `8.3297e-05` (n=321), max `0.01098164` (n=9987),
  min relative `3.63e-06` (n=573).  All 3233 best values are new strict DP
  records. Full machine-readable table: `outputs/03_new_records_all.json`
  (exact R_phi, R2, pmax, rank, D size, op chain).
* **Selected new records** (exact Decimal receipts, construction recipes in
  `outputs/03_exact_records.json`):

| n | R_phi (prefix) | R2 (prefix) | rank | |D| digits | top recipe |
|---:|---|---|---:|---:|---|
| 303 | 13.6712441214182167181638551287089... | 8.789370213322028160070... | 101 | 56 | F2[n21,k=13](B=n282) |
| 306 | 13.8097374813843167651206932940232... | 8.982359512151367994500... | 102 | 57 | F2[n21,k=13](B=n285) |
| 309 | 13.9396994800578518504352431402524... | 9.074594536583586450034... | 103 | 58 | F2[n21,k=13](B=n288) |
| 321 | 14.4913184825632297571782031680820... | 9.313783496406481030506... | 107 | 60 | add(n9,n312) |
| 600 | 27.0619223712730431676372330756713... | 17.633275858984510378934... | 200 | 111 | F2[n21,k=13](B=n579) |
| 3000 | 135.235186474329160161830650491969... | 88.265119244517146627391... | 1000 | 555 | F2[n21,k=13](B=n2979) |
| 9999 | 450.726958034636180248871408369617... | 294.204111819112921147650... | 3333 | 1851 | F2[n21,k=13](B=n9978) |

  Exact D sizes (propagated with integer coset counts) first values:
  n303 `97904786306851538124966686982168465583445368818694194959`,
  n306 `319363685433583472702611626386700092294072331757431147561`,
  n309 `1174964023237181024229995104693829263219672721634173997011`.
  `rank=n/3` for every retained record.

## 2. Exact pmax fixed point, H maps, asymptotic R_phi/n

Fresh Decimal recomputation (prec 150) of all atoms n3..n21 and cosets
0,+t for n21,n12 (`scripts/02_asymptotics.py`, `02_exact_tokens.json`).
Hitting Z equality: `|Z_A(0)-Z_A(t)|=6.4e-158` (n21), `1.4e-158` (n12).

* `H_A(p)=max(p, max_k[(1-p)q_{A,0}[k]+p q_{A,t}[k]])`.
* **Fixed point** (identical for A=n21 and A=n12 to >150 digits):
  `p* = 0.5260475418008435153238273859896598040768669968576175172599...`
  Active coordinates: `k*=13` for n21, `k*=10` for n12.
  `H_A(p)>p` and strictly increasing for `p<p*`; `H_A(p)=p` for `p>=p*`.
  The active-line slope at `p*` is `lambda_21=0.113332609257163180893...`
  (n21), `lambda_12=0.137172119833950295169...` (n12), both in (0,1):
  attracting contraction below `p*`, fixed plateau above.  Exact residue of
  the fixed equation is `<4e-161` from Decimal last-digit rounding.
* **Rates** (exact Decimal):
  - `gamma_21=(R_21(0)-delta_21 p*)/21 = 0.0450754588091453278950621047272676807100671...`
  - `gamma_12=(R_12(0)-delta_12 p*)/12 = 0.04643498454347987000804413665103061479065...`
  - best atom rate `n21`: `0.045090371912767581356...`; all atoms > gamma_21.
  - `gamma_12-gamma_21=0.00135952573433454211298...`
* **Infimum proof (under the exact recurrence)**: all reachable `p<=p*`;
  every atom rate and every incremental cost/length `(R_A(0)-delta_A p)/n_A`
  is `>=gamma_21`, so by induction every closure record has `R/n>=gamma_21`.
  Repeating `F2[n21]` from any base drives `p->p*` and `R/n -> gamma_21`, so
  `inf_n R(n)/n = gamma_21`, **not attained at any finite n**.
* **Finite best value**: at N=9999 the minimum `R/n` is at **n=9996**:
  `R/n = 0.04507549210015911656408826139...`, gap `3.3291e-8` above gamma.
  Exact residue constants `L_r=lim(R(n)-gamma_21 n)` for n mod21:
  r0 `0.00033277697383...`, r3 `0.0174454019920...`, r6 `0.0220962048276...`,
  r9 `0.0133801022472...`, r12 `0.0166470857858...`, r15 `0.0113827080319...`,
  r18 `0.00881004689318...`.
* **pmax convergence**: exact `p*-p(n)` contracts by exactly `lambda_21` per +21
  step along residue-3 chain (`ratio=0.113332609257163180893...` to 40 digits).
  By n>=~2100, `p(n)=p*` to 80 digits.  Best tower pattern through 9999:
  for all n>=303, n!=6 mod21 uses `F2[n21,k=13](B=n-21)` except one
  `n=2847=F2[n12,k=10](B=n2835)` (residue-0 tower plus one n12 block);
  all n=6 mod21 use `add(n9, n-9)` where n-9 residue-18 follows its F2[n21]
  chain.  This is an eventually periodic (period 21) tower, no period-2 cycle;
  the residue-6 chain's additive n9 seed repeats each block.

## 3. Alternate A cosets, rank-1 functionals, multi-column U on nested records

`scripts/04_alt_multicol.py`, `outputs/04_alt_multicol.json`. Seeds 9704xx.

* **Full spectra** n21 (823543 cosets) and n12 (2401 cosets): only **2 cosets**
  (`+-t*`, codes 17003/100989 for n21; 686/1715 for n12) lie below `R_A(0)`.
  Minimum loss above baseline is huge: `0.0558860670` (n21), `0.0485472183`
  (n12).  Scalar `c*t` table c=0..6: n21 deltas
  `[0, +5.953e-4, -0.07895, -0.12408, -0.12408, -0.07895, +5.953e-4]`;
  n12 `[0, +3.5519e-3, -0.09553, -0.12034, -0.12034, -0.09553, +3.5519e-3]`.
  Alternate cosets c=+-2,+-3 (and all others) are strictly worse; H_c at nested
  pmax never compensates.  No non-minimal A coset can improve the best
  single-column recurrence.
* **Rank-1 non-coordinate functionals** `a in F7^n` on nested records
  n=24,33,45,54,60,63,72,150,300 (fresh generative samples of the exact nested
  D records; train/test split): random-start coordinate ascent never exceeds
  the best coordinate on held-out sample; genuine two-coordinate exhaustive
  sample scan at n45,n72 is worse by `-1.59e-4` (A=n21) and `-9.5e-4` (A=n12)
  or more.  Best single-column gains match `delta_A * pmax_B` within sampling
  error (e.g. n300 A21 `0.00031318`, A12 `0.00186847`).
* **Multi-column / rank>=2**: for nested records, effective-space hyperplane
  search gives `Hmax_B = max_{b!=0} P(b.y=0)` in `[0.646,0.749]` (test sample;
  n24 0.745, n45 0.747, n72 0.720, n150 0.744, n300 0.647).  Any rank>=2 map
  toward A with image containing t* has `gain <= delta*H - loss*(1-H)`; at
  H<=0.749 this is `-1.96e-2` (n21) and `-2.15e-2` (n12) or lower, far below
  the coordinate gain `~3.1e-4` / `~1.87e-3`, and even below zero.  The
  threshold for exclusion vs coordinate is Hcrit `~0.995` (n21), `~0.968`
  (n12); observed Hmax is far below both.  Direct random rank-2 trials over
  n=24..300 give best gains `-0.40` to `-0.54` (far worse than baseline 0).
  **No multi-column/rank>=2 candidate improves any nested source.**  These are
  sample-heuristic bounds for huge nested D (not a formal proof); the alternate
  coset exclusion is exact from full spectra.

## 4. Exactness notes / limits

* First-level D sizes and Phase96 w2 nested R_phi/R2 receipts match exactly
  for all 7 coincident lengths (45,54,57,60,63,69; n72 R_phi matches but our
  tie-chosen pmax coordinate gives a smaller valid D size 20445514008415 vs
  the first-level tie receipt 20466715513399; n66 is strictly lower than its
  first-level receipt by `1.5166e-4`, so not comparable).
* Deep new records are exact Decimal replays of their recursive recipes
  (R_phi, R2, Ea, target, C_full, R_full, pmax) and exact integer D sizes;
  their K matrices are implicit in the recurrence recipe, not materialized.
* No R_phi<=0, no negative R2 at any reported record; no Theta/global proof.

## Files
- `scripts/lib97.py` — independent atoms, coset tables, DP, exact replay, metadata.
- `scripts/01_dp_extend.py` — closure to N=9999 + additive baseline comparison.
- `scripts/01b_checks.py` — tolerance equality and second-best gap checks.
- `scripts/02_asymptotics.py` — exact tokens, p*, H maps, rates, convergence.
- `scripts/03_exact_records.py` — exact Decimal replay of all records & validations.
- `scripts/04_alt_multicol.py` — alternate cosets, rank1, Hmax/rank2 search.
- `outputs/01_dp_extend.json`, `01b_checks.json`, `02_asymptotics.json`,
  `02_exact_tokens.json`, `03_exact_records.json`, `03_new_records_all.json`,
  `04_alt_multicol.json`, logs; `submission.json`, `submission.md`.
