# qd-p3-w20 — Round 2: d=10 split-partition ceilings and constructions (non-5+5)

- **Agent:** `qd-p3-w20`, Pod 3 Round-2 (`pod3_d10_push`)
- **Write scope:** this directory only; Round-1 outputs read-only. No agents spawned, no git, no installs.
- **Environment:** `CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- **State:** best verified d10 is **M=134753** (canonical-PS 5+5 Gao; only referenced, not re-claimed here); target **135093**.
- **Status:** exact computational/conditional ceilings and constructive witnesses; **no new witness M>134753; no baseline beat.**

## 1. Headline result

For every nontrivial integer partition of 10 other than 5+5 (40 partitions), the pure product, best feasible heterogeneous-Gao construction, and conditional Gao/coarsened ceiling are all **≤ 134753**, and for the 16 partitions that do not coarsen to 5+5 the maximum ceiling is **128894**. **No non-5+5 split reaches target 135093**; the only ceilings equal to 134753 are partitions that can be regrouped into 5+5 (which reproduce the known best object, not a new one).

| split | pure product | best feasible Gao/product found here | conditional Gao/coarsened ceiling | pinned verifier |
|---|---:|---:|---:|---|
| **4+6** (108×1120) | 120960 | **121106** (Gao; verified) | **122364** | accepted, beats=false |
| **3+7** (33×3686) | **121638** | 121638 pure (Gao profile gives 119124) | **126666** | accepted, beats=false |
| **2+8** (10×12143) | **121430** | 121430 pure (Gao profile gives 115022) | **128894** | accepted, beats=false |
| **1+9** (3×39652) | **118956** | 118956 pure (Gao profile gives 116131) | **124606** | accepted, beats=false |
| **4+4+2** | 116640 | **116680** (Gao 4+4 =11668, ×10) | 128894 (coarsening 2+8) | accepted, beats=false |
| **3+3+4** | 117612 | **117744** (Gao 3+4 =3568, ×33) | 126666 (coarsening 3+7) | accepted, beats=false |
| *5+5 reference (excluded)* | *134689* | *134753 canonical PS* | *134753 (t=8 canonical)* | *prior round* |

**Best pinned-verified witness in this directory overall:** `qd-p3-w20-d10-split3x7-product-M121638.json` (M=121638, d=10; accepted). **Best Gao-improved split witness:** `qd-p3-w20-d10-split4x6-Gao-M121106.json` (M=121106; +146 over its pure product; accepted).

## 2. Exact factor census and transversal bounds

Factor codes are exact verified independent sets in Z7^d (d1={0,2,4}; d2 M10 and d3 M33 exact MILP/MIS; d4..d8 campaign/prior seeds; d9 best round-1 Gao M39652 plus variants).

For each factor code `I` we computed exactly over Z7^d by separable cyclic 3^d box sums:
- **private pairs** `(r,q)`: q outside I with `N[q]∩I={r}`;
- exact graph `G_Q` on private pairs with edge `i~j` iff `q_i~q_j` (cyclic Chebyshev ≤1 in all coords);
- exact **transversal constraint**: selected endpoint-disjoint private pairs admit independent complementary transversals `P_H,P_V` iff the selected induced subgraph `G_Q[S]` is bipartite (a proper 2-colouring chooses orientations); pairs sharing a centre are mutually exclusive. The resulting binary selection/colouring MILP (HiGHS) gives `t_max`.

| factor | M | private pairs | distinct centres | G_Q edges | G_Q components | t_max (transversal) | MILP status | full-t feasible profile (a,t,s,o,h,v) |
|---|---:|---:|---:|---:|---:|---:|---|---|
| d1 | 3 | 2 | 2 | 1 | 1 | **2** | optimal (0) | (3,2,2,0,1,1) |
| d2 | 10 | 4 | 4 | 2 | 2 | **4** | optimal (0) | (10,4,6,6,0,0) |
| d3 | 33 | 4 | 4 | 2 | 2 | **4** | optimal (0) | (33,4,31,23,4,4) |
| d4 | 108 | 6 | 6 | 2 | 4 | **6** | optimal (0) | (108,6,102,102,0,0); round-1 t=2 profile (108,2,108,102,2,4) |
| d5 (seed) | 367 | 7 | 7 | 2 | 5 | **7** | optimal (0) | (367,7,361,341,9,11); canonical PS t=8 profile (367,8,367,322,26,19) |
| d6 (M1120) | 1120 | 238 | 234 | 106 | 137 | **234** | optimal (0) | (1120,234,959,493,190,276) |
| d7 | 3686 | 1261 | 1257 | 2929 | 91 | **1257** | optimal (0) | (3686,1257,2429,2429,0,0) |
| d8 | 12143 | 2194 | 1866 | 7657 | 149 | **1602 incumbent; proved upper bound 1866 (=centres)** | time limit (1) | (12143,1602,10541,10541,0,0) |
| d9 Gao M39652 | 39652 | 2877 | 2825 | 2264 | 1578 | **2825** | optimal (0) | (39652,2825,36827,36827,0,0) |
| d9 seed M39644 | 39644 | 2874 | 2825 | 2215 | 1385 | **2825** | optimal (0) | — |
| d9 product M39636 | 39636 | 3000 | 2916 | 1162 | 1970 | **2916** | optimal (0) | — |

For d8 the global MILP reached incumbent t=1602 within its limit; the rigorous upper bound is the number of distinct private centres = 1866. A component-decomposed MILP (`tmax_d8_components.py`, `tmax_d8_components_report.json`) proved the 1101-vertex component optimal (value807) and timed out on the 746-vertex component (incumbent507; total collected1597), so exact t8 remains in [1602,1866]. All ceilings below use the **rigorous** 1866 bound; using the incumbent 1602 would only tighten them.

### Heterogeneous Gao ceiling (the exact bound used)

For two factor codes with profiles `(a_i,t_i,s_i,o_i,h_i,v_i)` (Gao Lemma 1), the heterogeneous product has
`M12 = (a1-t1)(a2-t2) + t1*s2 + s1*t2`.
If auxiliary sets satisfy `s_i <= a_i` (equivalent to no independent set in factor i larger than the selected factor code `a_i`; a violation would itself be a new lower-dimension record), then
`M12 <= a1*a2 + t1*t2`.
Using the exact `t_max` values (and proved centre bound 1866 for d8) gives the binary conditional ceilings:

- **4+6:** `108*1120 + 6*234 = 120960 + 1404 = 122364`
- **3+7:** `33*3686 + 4*1257 = 121638 + 5028 = 126666`
- **2+8:** `10*12143 + 4*1866 = 121430 + 7464 = 128894` (t8=1602 would give 127838)
- **1+9:** `3*39652 + 2*2825 = 118956 + 5650 = 124606`
- *5+5 reference:* `367^2 + 8*8 = 134753` using canonical-PS t=8 (campaign seed t=7 gives 134738).

For multi-part partitions, every product/Gao binary tree coarsens at its root to a split `a+(10-a)` where `a` is a subset sum of the parts. Using the best known verified code in each intermediate dimension (d6=1120, d7=3686, d8=12143, d9=39652) gives the coarsened ceilings in the table; e.g. 4+4+2 max is achieved by coarsening to 2+8 (`128894`), and 3+3+4 by coarsening to 3+7 (`126666`). Full table of all 40 nontrivial partitions is `partition_ceilings_report.json`.

### d9 + d1 variant check

The three d9 factor variants give:
- Gao M39652 (t=2825): pure `3*39652=118956`, Gao ceiling `118956+2*2825=124606`, actual translated profile Gao `116131`.
- seed M39644 (t=2825): pure 118932, ceiling 124582.
- product M39636 (t=2916): pure 118908, ceiling **124740**.

Thus d9+d1 combinations are far below 134753; no relevance to the target.

## 3. Constructed witnesses (explicit, pinned-verified)

All points are explicit integer Z7^10 coordinates; each set has `claimed_M = len(points)`. Gao witnesses use the 7-block heterogeneous Gao product with all factor sets independent and all 21 block pairs cross-separated (asserted in `build_split_witnesses.py`), then materialized.

| file | split / construction | M | sha256 | pinned verifier |
|---|---|---:|---|---|
| `qd-p3-w20-d10-split4x6-Gao-M121106.json` | 4+6 Gao d4 round-1 gadget (108,2,108,102,2,4) × d6 full gadget (1120,234,959,493,190,276); blocks 93916+986+380+552+23868+468+936 | 121106 | `4909e2e3645e302dd9ff5cb415ffd760923b7bc2133d862fe63e0d724db66ef7` | accepted, 12/12, beats=false |
| `qd-p3-w20-d10-split3x7-product-M121638.json` | pure product d7×d3 | 121638 | `b3c48d7f6db023390b6ad97c2f7b698bd4ee2dacd91ff3fe22b3b658691fe319` | accepted, 12/12, beats=false |
| `qd-p3-w20-d10-split2x8-product-M121430.json` | pure product d8×d2 | 121430 | `16e74f3330e771e88c0ef1000b763f2eb2a9aeff61b4f66fdbf52a26e6968a23` | accepted, 12/12, beats=false |
| `qd-p3-w20-d10-split1x9-product-M118956.json` | pure product d9 M39652 × d1 M3 | 118956 | `22347a469cbb5744b06712888b6c77ca62bb27378025f34bcbf23b61c680f891` | accepted, 12/12, beats=false |
| `qd-p3-w20-d10-split4x4x2-Gao-product-M116680.json` | Gao d4×d4 M11668, ×d2 M10 | 116680 | `3109316beb6e2fd9cecd55dcb13e39f7c37ddcb6134d1c72949ac7119df0a7ce` | accepted, 12/12, beats=false |
| `qd-p3-w20-d10-split4x3x3-Gao-product-M117744.json` | Gao d3×d4 M3568, ×d3 M33 | 117744 | `66b805fc3598cf23de7c6e3e1593d53c5d012bf33d39f3adda0107ee81cbf578` | accepted, 12/12, beats=false |

Verifier command (from campaign root `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`):
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness <witness.json> --json-out <report.json>
```
Reports: `verifier_d10_split*.json` (and stdout/stderr logs). All witnesses are below 134753 and far below 135093; exact big-int comparisons `M*10^160 > 32588407547461085^10` are False.

## 4. Partition totals (all nontrivial partitions of 10, excluding 5+5)

- Nontrivial partitions excluding 5+5: **40** (41 nontrivial partitions of 10 total; [10] excluded as the whole problem).
- Maximum **pure product**: **121638** at [7,3].
- **16** partitions cannot be coarsened to 5+5; their maximum coarsened conditional ceiling is **128894**.
- **24** partitions can be coarsened to 5+5; their maximum ceiling is **134753** (equal to the known best 5+5 Gao object, not an improvement; no new construction).
- Maximum ceiling over all 40 = **134753**; **none >134753**; **none reaches 135093**.

## 5. Scripts, outputs, exact commands

```bash
ROOT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMP="$ROOT/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
W="$CAMP/runs/round2/pod3_d10_push/agents/qd-p3-w20"
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd "$W"
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u prepare_factors.py > prepare_factors.stdout.log 2> prepare_factors.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u factor_private_stats.py > factor_private_stats.stdout.log 2> factor_private_stats.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u d9_variant_stats.py > d9_variant_stats.stdout.log 2> d9_variant_stats.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u tmax_d8_components.py > tmax_d8_components.stdout.log 2> tmax_d8_components.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u partition_ceilings.py | tee partition_ceilings.stdout.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u scan_gadget_profiles.py > scan_gadget_profiles.stdout.log 2> scan_gadget_profiles.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u build_split_witnesses.py > build_split_witnesses.stdout.log 2> build_split_witnesses.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u analyze_split_results.py > analyze_split_results.stdout.log 2> analyze_split_results.stderr.log
cd "$CAMP"
for w in "$W"/qd-p3-w20-d10-split*.json; do
  CUDA_VISIBLE_DEVICES="" $PY -B -W error checks/verify_lower_and_quantum.py --witness "$w" --json-out "$W/verifier_d10_split_$(basename "$w" .json | sed 's/^qd-p3-w20-d10-split//').json"
done
```

Key artifacts: `factor_private_stats.json`, `private_pairs_*.npz`, `gadget_profiles_full_t.json`, `partition_ceilings_report.json`, `split_summary.json`, `split_witnesses_report.json`, `factor_d*.npy`, `tmax_d8_components_report.json`, all `verifier_d10_split*.json`, scripts and captured logs above.

## 6. Honest limitations

- All Gao ceilings are **conditional on `s_i <= a_i`** for the selected factor codes (auxiliary sets no larger than the known factor code); unconditional global optimality of the factor codes or of the d10 split maximum is not claimed.
- d8 exact tmax is not proven: incumbent 1602, rigorous centre upper bound 1866; the stated ceiling 128894 uses 1866. Component MILP closed 1101-vertex component but timed out on the 746-vertex one.
- Constructed Gao witnesses use translation auxiliary sets and the exact tmax transversal selections; they are constructive lower bounds, not exhaustive optimizations over all subsets/auxiliaries. 3+7/2+8/1+9 pure products beat their translation-Gao profiles in this scan.
- Multi-part ceilings use coarsening at the binary root over best known intermediate codes; other non-Gao constructions in those splits are not ruled out globally.
