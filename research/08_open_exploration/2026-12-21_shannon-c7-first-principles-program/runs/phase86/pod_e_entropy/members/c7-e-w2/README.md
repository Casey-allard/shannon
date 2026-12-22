# c7-e-w2 (p86-w2) — Phase 86 independent deep n12 D153 search

**Status:** FINAL. Baseline verified exact; exhaustive single-column replacement completed; fresh-seed multi-strategy search completed; **NO strictly lower n12 value and no R_phi<=0**.

## Baseline verification (independent, all exact checks PASS)

- K12 canonical RREF, rank **4**, pivots **[0,1,2,3]**.
- Hitting: **bad 0 / 2400** by 2400-bit column masks **and** by direct enumeration of all 2400 nonzero codewords cK, c in F7^4\{0}.
- D = signed kernel: **153** vectors by RREF free-column ternary enumeration (3^8) **and** by brute scan of all **3^12 = 531,441** signed vectors; sets equal; weight histogram `[1,0,0,2,4,8,8,20,30,32,32,14,2]` (weights 0..12).
- Exact Decimal100/120 R_phi = `0.5590882802896152056630725901889409042927173821518227454162834114461013681824339571279788788947826285`,
  matching the brief prefix `.5590882802896152056630725901889`; Decimal80 and Decimal120 agree to 90 digits.
- `R2 = 0.3340663669789650848280950653460159144095213622749863824858068667641850221758500820560338694707328696`
- `R_J = 0.2517945674526475700416343181038638940108160055247186233696353084538430599849432871880655288424957760`
- `R_full = -0.1444046802902038821852960972220768197006759656286197987877236841665416546574379712037227998229104578`
- Exact subset DP over all 12! orders on the fixed D: identity order is a global R_phi optimum; alternative order `[0,1,8,3,4,11,10,9,7,6,5,2]` is an exact Decimal tie (delta 0E-109).

## Exhaustive single-column replacement sweep

- 12 columns x **2401** vectors = **28812** vectors screened with exact masks; **1498** unique sign-quotiented feasible hitting states evaluated exactly (RREF/D/trie).
- Strictly better (float < baseline by 1e-11): **0**; exact ties (<=baseline+1e-9): **5** (Decimal100: one delta 0, four +1e-129 rounding-noise ties; symmetry copies; `outputs/02b_ties_decimal.json`).
- This sweep covers every one-column move (scalings, shears, single-entry edits in every gauge). Best non-tie candidate: R_phi `0.568593578665217838687874987082434912469070393380700732944507295909143258815764303182421474` (D 139) — strictly worse.
- Lowest D seen: **119** (R_phi much worse); baseline D153 remains the R_phi record.
- Per-column uncovered-unique word counts (U_j) and feasible counts: see `outputs/02_colrepl_sweep.json`.

## Fresh-seed multi-strategy search (seeds 860101..860105)

| worker | seed | strategy | seconds | proposals | exact evals | accepted | best R_phi |
|---|---|---|---|---|---|---|---|
| evo | 860104 | evo wide | 48.0 | 25057 | 25066 | 0 | 0.559088280289616 |
| ils | 860103 | ils wide | 48.0 | 32700 | 27217 | 2178 | 0.559088280289616 |
| order | 860105 | order | 40.0 | 23554 | 23554 | 3098 | 0.559088280289616 |
| sa | 860101 | sa | 48.0 | 29735 | 26123 | 2754 | 0.559088280289616 |
| sa | 860102 | sa wide | 48.0 | 27119 | 26955 | 1839 | 0.559088280289616 |

- Totals: **138165** proposals, **128915** exact evaluator calls, **9869** accepted moves across 5 workers.
- Moves: feasible single-column replacement (uniform over exact hitting replacements), feasible 2/3/4-column replacement (residual-cover completion), column order swap/insertion/reversal, kicks, SA/ILS/evolution/order. Sign flips are exact symmetry (masks[v]=masks[-v], trie metrics invariant); all states are rank4 and hitting bad0/2400.
- Seeds are fresh and distinct from prior phases (phase85 used 85xxxx; phase84 84xxxx).
- **No worker found R_phi below baseline (float threshold 1e-11); no candidate passed strict Decimal improvement.**
- Gauge invariance: GL(4,7) row mixing is an exact relabeling in the intrinsic column representation (RREF key/metrics unchanged); column sign flips and column permutations are accounted for.
- No propagation: n12 unchanged, so n33 = n21 D7721 (+) n12 stays rank11 D1181313 R_phi `1.505986090457734414...`.

## Honest limits

Finite exhaustive (single-column, fixed-D order DP) + stochastic local searches only; not a global n12 optimum proof and not an all-n proof. `R_phi` remains the sole live positive entropy relaxation; corridor unchanged; EOH out of scope.

## Files

`scripts/n12_lib.py`, `01_verify_baseline.py`, `02_sweep.py`, `03_search.py`, `04_finalize.py`; outputs `01_baseline.json`, `02_colrepl_sweep.json`, `03_search_*.json`, `04_summary.json`.
