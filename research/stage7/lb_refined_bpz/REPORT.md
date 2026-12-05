# Stage 7 Priority #1 Report: Refined `>7`-Letter BPZ Alphabets (`lb_refined_bpz`)

**Verdict:** **Negative (`no breakthrough`).** Splitting `baseR5`'s frontier sets `{A, D, H, V, O}` into finer separation-signature classes or individual singletons raises the 1D weighted Lovász ceiling $\vartheta_w(\Gamma_{\mathrm{ns}})$ from `367.817755` (`m=7`) to `368.430322` (`m=63`, losslessly twin-merged to `m=40`), and raises $\bar\chi_{fw}(G_{63}, w)$ to `371.000000`, because `B` and `N` overlap (`32` vertices) and frontier vertices avoid proper subsets of `H` and `V`. However, exact integer optimization closes `q=2` (`d=10`) strictly below `Wave25Lower.lean` (`3.258839180620259`, `d=10` target `>= 135,092`): warm-started CP-SAT on `m=63` settles at `best = 134,753` with rigorous solver upper bound **`ub = 135,080 < 135,092`**. Moreover, the entire `705`-vertex union graph `H_705 = I0 ∪ I1 ∪ X ∪ O` has exact **`alpha(H_705) = 367` (`OPTIMAL`)**.

## Exact Results Observed (`test_refined_bpz.py`, `test_noO_atom.py`, `test_noO_atom2.py`, `test_q3_compact.py`)

| Alphabet Variant | `m` | $\vartheta_w(\Gamma_{\mathrm{ns}})$ (`5D rate`) | $\bar\chi_{fw}$ / Clique-LP `q=2` | Exact `q=2` (`d=10`) vs `134,753` / `135,092` | Exact `q=3` (`d=15`) vs `49,652,823` |
|---|---|---|---|---|---|
| `base7` (`B,N,A,D,O,H,V`) | `7` | `367.817755` (`3.25931652`) | — | **`134,753`** (`OPTIMAL`) | `S3b` family `< Wave25` |
| `sig_partitioned` (`baseR5` + `O`) | `13` | `367.817756` (`3.25931652`) | — | **`134,753`** (`OPTIMAL`) | — |
| `sig_noO` (`baseR5 \ {O}`) | `9` | `367.817757` (`3.25931652`) | — | **`134,753`** (`OPTIMAL`) | — |
| `singleton_noO` (`m=63`, lossless `m=40`) | `63 -> 40` | **`368.430322`** (`3.26040142`) | $\bar\chi_{fw}=371.0$, LP `q2 = 137,641` | Warm CP-SAT: **`best = 134,753`, `ub = 135,080` (< `135,092`)** | — |
| `compact_merged_14` | `14` | `368.109502` | `21` cliques | **`134,721`** (`OPTIMAL`) | `49,436,314` (`3.25788992`, `ub = 50,789,331`) |
| `compact_merged_11` | `11` | `368.081606` | `14` cliques | **`134,721`** (`OPTIMAL`) | `49,456,244` (`3.25797746`, `ub = 50,285,700`) |
| `H_705` full vertex union (`1,993` edges) | `705` | fast-SCS `367.5744` (`cap = 135,110.9`) | — | **`alpha(H_705) = 367` (`OPTIMAL`)** | — |

## Key Structural Conclusion
1. Splitting the existing `baseR5` frontier points cannot break `135,080 < 135,092` at `q=2`, and losing `O`-separation structure when greedily merging `m=40 -> 14, 11` slightly *lowers* `q=2` (`134,753 -> 134,721`) and locks `q=3` below `49.46M << 49.65M`.
2. Any refined-alphabet improvement beyond `baseR5` must change the underlying large independent cores (`B`, `N`) or `(I0, I1, X)` triples jointly rather than sub-partitioning `baseR5`'s fixed `705` vertices.
