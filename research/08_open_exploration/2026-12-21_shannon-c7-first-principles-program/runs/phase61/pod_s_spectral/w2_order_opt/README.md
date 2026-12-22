# Phase 61 / Pod S / c7-s-w2 — order/edits around D153: **new R_phi .564248133096**

**Write scope:** this directory only (`runs/phase61/pod_s_spectral/w2_order_opt/`).
No git/installs/pycache/other-pod writes.

## HEADLINE: coordinate order improves Phase60 D153 record

Base D153 K RREF rows (4×12,F7) from Phase60:
```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```
**Best order perm = [0,1,2,4,5,9,3,8,11,6,7,10]**
(ordered K rows in `02_witness_verified.json`).  Direct independent enumeration
of all3^12=531441 ternary vectors + trie_lib.eval_D confirms:
- **Rphi=.5642481330958664** (was .5650165430592486, **Δ=−.0007684099634**),
  R2=.3392741907888173, R_J=.2557037819542387, R_full=−.1475734498964143,
  Ea=4.034708077850381, target=2.3758887122106733, Cfull=.10770974002124675.
- **D=153, rank4, hitting True all2400 nonzero/0bad.**
- EC ordered: [.5567064338431019,.5918465348337796,.5416174782452956,
  .5464215952332351,.7819225977834675,.9438310515172803,1,1,1,1,1,1].
  Full Ephi/Eneg, ordered rows, provenance in `02_witness_verified.json`.
- No Rphi≤0; Rphi positive record.

## Search (`01_order_edit.py`,16337 evals,30.6s)

- **Sign flip col0 invariant:** Rphi diff −4.4e−16, R2 diff0.0.
- **Exhaustive66 single swaps** from identity: no Rphi improvement; best R2
  single swap **.2194956745284884** (vs base .343297149).
- **Greedy swap hillclimb** from single best:0 steps (identity local min).
- **Multi-start greedy swaps:**25 random permutation starts (5-step hillclimb
  Rphi) +10 starts optimizing R2; found **perm [0,1,2,4,5,9,3,8,11,6,7,10]
  Rphi .5642481330958686, R2 .33927419078882615**.
- **Annealing swaps** 6000 iterations from best order: no further improvement.
- **Best R2 order** from multi-start: perm [2,10,4,7,0,9,5,3,6,11,1,8],
  **R2=.06668604284844148**, Rphi=.6818876320814118 (tradeoff; not Rphi target).
- **Local entry edits** around D153 in base order:288 rank4 checked, **105
  hitting** evaluated; best Rphi edit tied base .5650165430592482 (edits
  [0,0,6],[1,1,6],[2,2,6], symmetry-like), no improvement over Phase60 base;
  one-pass66-swap order optimization on top3 edits did not improve beyond them.
  No edit+order candidate beat .564248133096.

## Counts/timings
- Order search:16,337 unique permutation evals (cache),30.6s total incl edits.
- Edits:105 hitting evaluations,0.37s.  No Rphi≤0.

## Coverage gaps/caveats
- Multi-start greedy25 Rphi starts +10 R2 starts, annealing6000 swaps; not
  exhaustive over12!; no full Hessian/BnB order search; edits only single-entry
  and top3 order-optimized; no multi-edit hillclimb around new order.
- All numeric double; no exact rational certificate; no global-min/all-n proof;
  no finite-only Theta(C7) claim.

## Files
- `scripts/01_order_edit.py`
- `outputs/01_search.json`, **`02_witness_verified.json`**, `03_summary.json`,
  `run.log`
