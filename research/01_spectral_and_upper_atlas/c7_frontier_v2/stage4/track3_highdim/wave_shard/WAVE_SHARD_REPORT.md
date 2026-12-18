# Stage 4 Track 3 — Wave Shard Report (`K5` & `K6` Spectral/Lattice/Quotient/LNS Attack)

**Agent:** `wave-harmonics`  
**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/wave_shard/`  
**Target:** Shatter certified Lean 4 lower bound $\Theta(C_7) \ge 3.258839180620259$ via:
- **Shard A (`K5`):** $G_v^{(5)}$ (`16,807` verts, $d=9$ lift $367 b$), need $b \ge 113 \implies N_9 = 41,471$ (`3.258988`).
- **Shard B (`K6`):** $G_{\sigma^2}^{(5)}$ (`16,450` verts, $d=10$ lift $5 a^2$), need $a \ge 165 \implies N_{10} = 136,125$ (`3.261333`).

**Bottom-Line Verdict:** **ZERO witnesses beating `3.2588391806` found across exhaustive Lovász screening, 8.75M+ 5D lattice & dual-matrix searches, exact Phason-SAT (`K=2..8`), 5 exact `K6` symmetry quotients, and Free-Universe CP-SAT LNS (`|F| <= 1,500`, up to `66`-vertex simultaneous `OPTIMAL` moves).** Both `K5` (converged at **`b = 105`**, `N_9 = 38,535`, rate `3.232507`) and `K6` (converged at **`a = 146`**, `N_{10} = 106,580`, rate `3.182494`, including `73` antipodal pairs in `Q_negI`; cold non-$\sigma$ plateaued at `a = 142`) hit sharp structural & Lovász-efficiency ceilings quantified below.

---

## 1. Exact Structural & Spectral Theorems Proved

1. **Exact $k$-Coset Equivalence (`K5` & `K6`):**
   - **(`K5` 3-Coset Law):** $B_0 \in \mathcal{I}(G_v^{(5)}) \iff U_3 = B_0 \sqcup (B_0 + 2v) \sqcup (B_0 + 4v) \in \mathcal{I}(C_7^{\boxtimes 5})$. Thus $G_v^{(5)} = (C_7^{\boxtimes 5} \boxtimes \overline{C_7}) / \langle (v, 1) \rangle$. Beating `3.258839` requires $|U_3| = 3b \ge 339$ (`92.4%` of `ref367`) AND **$b / \vartheta(G_v^{(5)}) = 113 / 121.152 = 93.27\%$**, strictly exceeding `ref367`'s own unconstrained 5D efficiency (`367 / 401.94 = 91.31%`) and the proved `d=4` upper bound (`112 / 121.152 = 92.45%`).
   - **(`K6` 2-Coset Law):** $A \in \mathcal{I}(G_{\sigma^2}^{(5)}) \iff U_2 = A \sqcup \sigma^2(A) \in \mathcal{I}(C_7^{\boxtimes 5})$. Beating `3.258839` requires $|U_2| = 2a \ge 330$ (`89.9%` of `ref367`) AND **$a / \vartheta(G_{\sigma^2}^{(5)}) \ge 165 / 179.73 = 91.80\%$**, also exceeding `ref367`'s `91.31%`.
2. **Exact Lovász Screen Across All 45 Canonical `K5` Shifts (`k5_exact_lovasz_59.json`):**
   - Solved the symmetry-reduced abelian Cayley Delsarte/Lovász LP via `HiGHS` for all 45 canonical shifts $v \in \{0,1,2,3\}^5$ ($2v, 3v \notin \{-1,0,1\}^5$).
   - **44/45 shifts achieve exact $\vartheta(G_v^{(5)}) = \vartheta(C_7)^4 = 121.15219$**; only `[0,0,0,2,3]` drops to **`98.16943`** (exact spectral prune).
3. **Exact Weight $\le 2$ & Quotient Coset Obstructions (`K5`):**
   - **All 5 weight $\le 2$ shifts** (`[0,0,0,0,1]`, `[0,0,0,1,1]`, `[0,0,0,1,2]`, `[0,0,0,1,3]`, `[0,0,0,2,3]`) admit exact linear graph homomorphisms $\overline{G_v^{(5)}} \to \overline{C_7^{\boxtimes 4}}$ (`G_(1,1)^(2) -> (1,6)`, `G_(1,2)^(2) -> (1,1)`, `G_(1,3)^(2) -> (0,1)`, `G_(2,3)^(2) -> (0,1),(1,5)`), **provably capping $\alpha(G_v^{(5)}) \le \alpha(C_7^{\boxtimes 4}) \le 112 < 113$**.
   - All 8 canonical weight-3 shifts have **0** linear homomorphisms to $C_7^{\boxtimes 2}$.
   - **Quotient Coset Obstruction:** Any $\langle w \rangle$-invariant independent set of $G_v^{(5)}$ is identically valid in $G_{v - cw}^{(5)}$ ($\forall c \in \mathbb{Z}_7$). Thus every `2,401`-vertex quotient $G_v^{(5)} / \langle w \rangle$ with $\min_c \mathrm{wt}(v - cw) \le 2$ (including all `qdeg = 510` quotients with $v - w = \pm e_j$) is **provably capped $\le 112$** (`<= 105` for $7 \mid b$). Only irreducible `[5, 2, >=3]_7` planes can reach $k=17$ (`b=119`).
4. **Zero-Sum Hyperplane Compression (`K6` Circulant Obstruction):**
   - Since $\sigma^2$ preserves coordinate sum $\sum_{i=0}^4 x_i \pmod 7$, $G_{\sigma^2}^{(5)}$ decomposes into 7 $\sigma^2$-invariant hyperplanes $H_c$.
   - Any $5\times 5$ circulant dual lattice $M = \mathrm{circ}(c_0,\dots,c_4)$ of det $N \in [165, 210]$ with row sum $s = 1, 2$ collapses all lattice points onto $1$ or $2$ hyperplanes (`N=191, s=1/2` achieves $r_{\text{self}} = 1.9791$ on $H_0$ alone, crashing its zero-sum deep-hole radius to `1.4320`), while $s \ge 3$ forces inter-hyperplane spacing $7/s \le 2.333$ and caps $r_{K6} \le 1.6343$ (`N=164, s=4`).
   - Meanwhile, the $\sigma$-invariant orientation of `ref367` (`D = diag(1,-1,1,-1,1)`, shift `t=[0,2,0,2,0]+5*1`) has `365/367` $\sigma^2$-invariance (`73` disjoint 5-cycles) and `348/367` `-I`-invariance (`173` full antipodal pairs), yielding exact MIS `a = 146` (`2/5 * 365`, `0.04s` OPTIMAL) and exact antipodal MIS `70` pairs (`a = 140`).

---

## 2. Shard A (`K5`) Experimental Summary

| Stage / Family | Scope | Best `b` | `N_9 = 367b` | Rate $N_9^{1/9}$ | Notes |
|---|---|---:|---:|---:|---|
| C++ 5D Lattice Scanner (General `wt>=3`) | `A1` pow-cyc + `A2` 400k dual/Toep + `A3` idx-3 + `A4` 8.75M cyc + SA (`N=114..152`) | `K1=100` | — | — | Best `r_K5=1.9091` (`N=121` $11\times 11$ product); best `wt=5`: `N=119=7*17` dual `K1=98` |
| Phason-SAT `K=2,4,8` (57 general cands) | Exact CP-SAT + clique cuts | **`105`** | `38,535` | `3.232507` | `A2_sparse_dual_N119_id177791`, `v=[1,2,1,3,2]` (`K2=105` OPT); `SA_N125` & `Toep_N121` hit `103` |
| Free-Universe CP-SAT LNS (General `wt=3..5`) | Full `16,807` verts, 50 rds/seed, `|F|<=1,300` | **`105`** | `38,535` | `3.232507` | `SA_N115` `v=[1,3,4,5,4]` climbed `102->105`; `N119` held `105` (`chg=39` OPT); `N125/N121` held `103` |
| C++ 5D Lattice Scanner (Trap-Free `{2,3,4,5}^5`) | Zero `0`/`+-1` entries (zero 4D-flat trap!), 480 oriented shifts | `K1=98` | — | — | `SA_N126/N119/N133` hit `K1=98`; `SA_N123` hit `r_K5=1.8537` |
| Trap-Free Phason-SAT + Large-Window LNS | All 4 canonical `{2,3}^5` shifts, 65 rds, `|F|<=1,550` | **`105`** | `38,535` | `3.232507` | `[2,2,2,2,3]` (`v=[2,5,5,2,4]`) climbed `100->105`; `[2,2,2,3,3]=100`, `[2,2,3,3,3]=98` (`chg=45` OPT), `[2,3,3,3,3]=96` |

*(All `b <= 105` witnesses independently verified zero-edge in $G_v^{(5)}$ via `verify_k5_witness`.)*

---

## 3. Shard B (`K6`) Experimental Summary

| Stage / Attack | Graph / Size | Best `a` | `N_{10} = 5a^2` | Rate $N_{10}^{1/10}$ | Notes |
|---|---|---:|---:|---:|---|
| Berry-Phase & Deep-Hole Circulant Scan | All $5\times 5$ circulants `c in [-4..4]`, `2N in [320,440]` & `N in [160,225]` | — | — | — | Pruned structurally: `s=1,2` crushes onto $H_0$ (`hole<=1.432`); `s>=3` caps `r_K6<=1.6343` |
| C++ Bitset XOR-1-for-2 ILS: `Q_K4` (`<-I,rho>`) | `1,812` nodes (`1,672` wt-4), avg deg `294.0` | `128` | `81,920` | `3.099838` | `34` quotient nodes, 35s (10 thr) |
| C++ Bitset XOR-1-for-2 ILS: `Q_rho` | `4,746` nodes, avg deg `406.3` | `131` | `85,805` | `3.114234` | `67` nodes, 40s (10 thr) |
| C++ Bitset XOR-1-for-2 ILS: `Q_negrho` | `6,476` nodes, avg deg `557.7` | `137` | `93,845` | `3.142253` | `70` nodes, 40s (10 thr) |
| C++ Bitset XOR-1-for-2 ILS: `Full_K6` | `16,450` nodes, avg deg `711.0` | `137` | `93,845` | `3.142253` | Cold random start, 60s (10 thr) |
| C++ Bitset XOR-1-for-2 ILS: `Q_negI` (`-I`) | **`8,030` pairs**, avg deg `687.1` | **`142`** | `100,820` | `3.164861` | **`71` pairs** cold (0/142 overlap with `ref367_sigma+5`!), beat `ref367_negi` (`70` pairs)! |
| Free-Universe CP-SAT LNS on `Q_negI` | `8,030` pairs, 65 rds, `|F|<=950` pairs | **`146`** | **`106,580`** | **`3.182494`** | `ref367_negi140` jumped `70->73` pairs (`a=146`) in `0.01s`; cold `Q_negI` locked at `71` pairs (`142`) |
| `ref367_sigma+5` Phason Clouds (`+1..+3`/site) | `|U| = 725, 1076, 1427` around `ref367_sigma+5` | **`146`** | `106,580` | `3.182494` | `|U|=725` proved **`a=146` OPTIMAL** (`outside_ref=0`); `+2/+3` held `146` |
| Anti-`ref367` Melting LNS + Non-$\sigma$ Full LNS | Full `16,450` verts, 35+70 rds, `|F|<=1,338` | **`146`** | `106,580` | `3.182494` | Anti-`ref367` peeled max `9/146` verts (locked at `146`); cold non-$\sigma$ locked at `142` (`chg=27` OPT) |

*(All `K6` solutions verified 100% exact via the 2-Coset Verifier `|A U sigma^2(A)| == 2|A|` with zero $C_7^{\boxtimes 5}$ edges.)*

---

## 4. Files Produced (All Inside `wave_shard/`)
- `screen_k5_lovasz.py` -> `k5_exact_lovasz_59.json`
- `scan_k5_lattices.cpp` (`scan_k5_lattices`) -> `k5_lattice_candidates.json`, `k5_trapfree_candidates.json`
- `run_k5_phason_sat.py` -> `k5_phason_results.json`, `k5_lns_results.json`
- `run_k5_trapfree_lns.py` -> `k5_trapfree_lns_results.json`
- `run_k6_berry_phason.py` -> `k6_berry_phason_results.json`
- `solve_k6_quotients.cpp` (`solve_k6_quotients`) -> `k6_quotient_results.json`, `ref367_sigma_k6_seeds.json`
- `run_k6_lns.py` -> `k6_lns_results.json`
- `run_k6_melt_test.py` -> `k6_melt_test_results.json`
- `wave_shard.log`, `wave_shard_summary.json`, `WAVE_SHARD_REPORT.md`
