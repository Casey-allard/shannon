# Phase 92 Pod E `c7-w1` — optimized exact subset-DP / prefix-validation work on n21 D7721

**Member:** `c7-w1` (pod `pod_e_entropy`, parent `c7-pod-e`).
**Writes only under** `runs/phase92/pod_e_entropy/members/c7-e-w1/`.
**Verdict:** no strict Rphi improvement found; identity order is an exact global Rphi optimum (ties). No new record, Delta=0, propagation changes nothing. Corridor unchanged.

## What was done (all scripts under `scripts/`, outputs under `outputs/`)

1. **`01_build_D.py`** — reconstructed n21 D7721 from the brief K. Checks: K is canonical RREF, rank 7, pivots `[0,1,2,3,4,7,11]`; hitting bad `0/823542`; MITM 10+11 gives `D=7721`, every row in kernel, rows unique, weight histogram `{0:1,3:2,4:6,5:12,6:20,7:44,8:64,9:140,10:258,11:372,12:546,13:698,14:958,15:1374,16:1472,17:1058,18:510,19:156,20:28,21:2}`, sha256 row-major sorted D `34210b33065d800e90be4d034f1fbfbe60742f336f3f943cfa608cff7b0c54a5`. Baseline float: Rphi `.9468978101681502`, R2 `.6035790071967027`, RJ `.4161688672918098`, Rfull `-.4681753191386582`.
2. **`02_dump_data.py`** — dumps Dsig digits, normalized p and target (`4.413672744300883`) for C++ tools.
3. **`03_order_search.cpp`** (`fast_eval.hpp`) — multi-threaded SA/ILS over 21! orders using the validated two-valued phi (full m=2,3 k-loop). 240 s, 8 threads, seed 42, **428,747 evaluations**. Best ordered `[0,1,2,3,4,5,6,7,20,11,18,8,19,9,16,12,17,10,13,15,14]` at float Rphi `.94689781016824348` vs identity `.94689781016828789` under the same evaluator (a 4.4e-14 summation-order artifact). **Decimal120 proves the best order ties identity exactly for both Rphi and R2.**
4. **`04_cost_dp.cpp`** — optimized full-lattice exact DP (2^21 masks): per-mask ternary projection keys via three 3^7 lookup tables + 3-pass radix sort; child masses by column-major byte digits; cost `sum gm*phi(sum cm^2/gm^2)`; shortest-path DP and tight-edge path counting. **Phi branch bug was caught independently by w3 and fixed before any reported DP result** (for C in [1/3,1/2): s=sqrt((3C-1)/2), b=(1+s)/3 twice, a=(1-2s)/3 once, H=-2b ln b - a ln a). The full-table run was benchmarked at 4096 random masks 8 threads 0.591 s (144 us/mask) and launched, but **stopped at the parent's finalize instruction after 5:40 wall / 19:25 CPU, before writing a cost table**; `outputs/04_cost_dp.log` is only the checkpoint `tables built`. No result is claimed from it.
5. **`05_validate_prefix.py`** — validates the prefix-set cost decomposition against a direct trie evaluator. `phi_fast` vs full m=2..7 extremizer over 20,001 grid points maxdiff `2.22e-16`. Forward sum of `cost(S,j)` equals direct trie for identity/reversed/random orders within `3.8e-13` (same-order summation differences); C++ cost probes vs Python formula max abs `2.28e-15` over 42 (mask,j) pairs. RJ fixed to sum of `-ln(E[C])` per level.
6. **`06_decimal_eval.py`** — Decimal120 full-trie evaluator (piecewise phi verified against full m=2..7 extremizer; converged, agrees with w3's Decimal220 baseline through **116 fractional digits**; w3 noted last 4 digits of the brief's 149-digit token are a low-precision artifact). Identity Rphi =
   `0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027745`
   (= `06_decimal_eval.json`), R2 `0.603579007196691502605955030338760181368154087487...`, Rfull `-0.46817531913866795098...`. It also Decimal-validates w2's exact optimal order and first tight-path order: **both Rphi exactly equal identity to all 119 printed fractional digits**; R2 differs for w2's order (`.603688785831110...` vs identity `.6035790071966915...`), showing Rphi-optimal ties need not tie R2.
7. **`07_dp_analysis.py`** — prepared post-analysis for `costs_f64.bin`/`dp_f64.bin` (not run because the full table was stopped).

## Exact global order result

Independent peer **w2** (`members/c7-e-w2/outputs/dp_closed_result.json`) completed exact full-subset/closed-lattice DP: opt total `5.3605705544690299`, Rphi `.94689781016813335`; identity `.94689781016813424`; `dpopt - identity_total = -8.88e-16`; **full-subset optimal permutation count = 311,351,040**; tight states 20, tight edges 67, minimum non-tight edge slack `8.000006e-05`; 165 canonical tight closed paths verified equal in Decimal100. Our independent Decimal evaluator confirms w2's optimal order and first tight path equal identity Rphi exactly. Therefore **no order lowers Rphi; identity is globally optimal up to ties**.

## Propagation

Delta = 0, so no record is lowered: n21 stays `.946897810168119208...`; n30 `1.365863097384830186...`, n48 `2.186011801044858352...`, n51 `2.312760907552949395...`, n57 `2.581280576387224736...`, n60 `2.713944323996266582...`, n42 `1.893795620336238416...`, n39 `1.76704651382814737...`, n36 `1.6343827662191055...`, n33 `1.505986090457734414...` are unchanged. Periodic families unchanged.

## Hygiene / status

Pinned Python used (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`). Compiled ELF binaries were removed after use; no files written outside this member directory. Full 2^21 cost-table DP is **incomplete/stopped by finalize**; exact optimality claim rests on w2's completed exact DP cross-checked by our Decimal validation and heuristic/prefix checks.
