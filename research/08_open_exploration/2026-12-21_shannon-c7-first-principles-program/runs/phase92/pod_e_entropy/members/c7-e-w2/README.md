# p92-w2 — independent exact order DP for n21 D7721 (Phase 92, Pod E)

## Verdict

**No coordinate order lowers R_phi below the Phase77 n21 D7721 baseline.**
The identity order `[0,1,...,20]` is a global R_phi optimum over all 21! orders.
Exact DP minimum (high-precision edge sums) equals the baseline value

```
R_phi(n21 D7721, identity) = 0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336... (brief; trusted to digit ~145 per w3 prec220)
```

so **Δ = 0 and no propagated family record (n30, n48, n51, n57, n60, n42, n39, n36, n33, periodic families) changes.**

The optimum is highly degenerate: exact closed-lattice DP identifies **20 tight
closed states / 67 tight edges / 165 canonical closed paths**; the full
2^21 Boolean-lattice DP counts **311,351,040 optimal coordinate permutations**
(all exact ties to <1e-96 when recomputed in Decimal-100). The DP-reconstructed
canonical optimum `[0,1,2,3,4,5,6,7,8,9,12,13,15,18,10,11,14,16,17,19,20]` is
not the identity but ties it; identity is one of the optima.

## What was done

1. **Independent data generation** (`scripts/01_explore.py`): n21 D7721 was
   regenerated from the pinned K21 RREF by own MITM over `3^10 x 3^11`.
   `|D|=7721`, all rows distinct; weight histogram matches the known D7721;
   identity order float R_phi `.9468978101681422` matches phase86 `own_lib`
   (Decimal-100 own implementation `.946897810168119208484...`).
2. **Order theory / prefix cost decomposition**: for fixed D with
   `p(d)=u^{wt(d)}/Z`, the expected trie contribution of reading coordinate
   `j` after prefix coordinate set `S` depends only on `S`:
   `cost_phi(S,j)=sum_blocks gm*phi(sum_c (cm_c/gm)^2)`,
   `phi(C)=min Shannon entropy of 7-symbol laws with collision C`.
   `R_phi(order)=sum_i cost_phi(S_i,j_i)-target`. Both branches m=3,k=1 and
   m=3,k=2 (and m=2) are included; verified numerically that m>=4 never beats
   m<=3 for C in [1/3,1] (the minimizer for C in (1/3,1/2) is m=3,k=2; the
   w1 `04_cost_dp.cpp` one-branch bug does **not** affect this code).
3. **Exact closure-lattice compression** (`scripts/dp_closed.cpp`): two prefix
   sets inducing the same partition of D have identical remaining cost
   structure; any coordinate constant on blocks of `P_S` is a zero-cost read
   that never refines any descendant. The exact DP state is therefore the
   closure `Cl(S) = {j : P_{S u {j}} = P_S}`. Closed sets are intersections of
   pair-agreement masks (100,303 distinct agreement masks from 29,803,060
   pairs), computed by superset-AND zeta transform over all 2^21 masks.
   Result: **108,506 closed states** and **1,391,517 transitions**.
   Partitions are maintained incrementally along a BFS spanning tree of the
   closed lattice (3-ary counting-sort refinement), with 8 threads over
   depth-3 subtree tasks. Full run: **~19 s** on 8 cores.
4. **Exact DP and full Boolean-lattice cross-check**: DP over closed states in
   ascending mask order gives min total edge sum `5.3605705544690299` (double),
   identity edge sum `5.3605705544690307` (difference `-8.88e-16`, one ulp).
   A **full 2^21-mask x 21-transition subset DP** over the Boolean lattice
   using the same exact edge-cost oracle reproduces the optimum exactly
   (`closed diff = 0`) and counts 311,351,040 optimal coordinate permutations.
5. **Near-optimal certification** (`scripts/02_tight_highprec.py`,
   `scripts/03_extra_checks.py`):
   * only **20 closed states / 67 edges** have double slack <= 1e-11 (indeed
     unchanged up to 1e-5); **minimum slack among all non-tight edges is
     8.0000059920593003e-05** (state mask 15, coord 5);
   * all 67 tight edge costs recomputed in **Decimal(100)**: max
     |double - Decimal| = **4.441e-14** (non-tight spot checks incl. the
     min-slack edge: max diff 1.33e-15);
   * all **165** tight closed paths reconstruct to valid orders, and all path
     sums equal the identity Decimal total to **max deviation 8.94e-97**
     (Decimal precision noise); 6 distinct canonical optimal orders re-run
     through the full Decimal(100) sequential trie give `Rphi - baseline =
     0E-99` (exact tie at working precision);
   * 165 canonical orders are saved in `outputs/02_tight_highprec.json`.
6. **End-to-end algorithm validation on n12 D153**: the same binary
   (`-DNVAL=12`) on n12 D153 gives 428 closed states / 3,094 edges, optimum
   `2.9316374381884223`, matching phase86's exact full-subset DP value
   `2.9316374381884263` (diff 4e-15), and its full Boolean-lattice DP counts
   **25,920** optimal orders, exactly matching phase86's `n_optimal_orders =
   25920`. This validates phi, prefix costs, closure compression, DP and
   tie counting against an independent implementation.
7. **Propagation** (`scripts/04_propagation.py` -> `outputs/04_propagation.json`):
   Δ=0, every listed family value is unchanged.

## Files

- `scripts/dp_closed.cpp` — optimized exact closed-lattice + full 2^21 DP
  (build: `clang++ -O3 -std=c++17 -pthread -mcpu=native scripts/dp_closed.cpp -o outputs/dp_closed`; n12: add `-DNVAL=12`).
- `scripts/01_explore.py` — D generation, baseline, agreement-mask statistics.
- `scripts/02_tight_highprec.py` — Decimal(100) tight-subgraph validation.
- `scripts/03_extra_checks.py` — Decimal vs double spot checks.
- `scripts/04_propagation.py` — Δ=0 propagation ledger.
- `scripts/run_all.sh` — rebuilds binaries and reruns the full chain (compiled ELF binaries are removed from outputs afterward).
- `outputs/dp_closed_result.json`, `outputs/dp_closed.log` — final n21 DP
  result (closed + full subset DP, counts, slack).
- `outputs/tight_edges.txt`, `outputs/tight_states.txt` — near-optimal subgraph.
- `outputs/02_tight_highprec.json`, `outputs/02_tight_highprec.log` — Decimal
  validation, 165 canonical optimal orders.
- `outputs/dp_closed_n12_result.json`, `outputs/dp_closed_n12.log` — n12
  validation.
- `outputs/04_propagation.json` — propagation record.
- `outputs/D21.npy`, `outputs/D21.txt`, `outputs/D12.txt` — data.

## Honest precision caveat

Double edge-cost rounding is bounded well below the 8.0e-5 gap to the best
non-tight path (observed discrepancy <=4.44e-14 on tight edges, <=1.33e-15 on
spot checks). The Decimal-100 runs are reliable to ~95 fractional digits
(loss from accumulating thousands of terms and subtracting `target`); quoted
baseline tail beyond that comes from brief/w3 prec220. All tie claims are
consistent at the working precision and are backed by the isolated tight
subgraph and the 8e-5 gap.
