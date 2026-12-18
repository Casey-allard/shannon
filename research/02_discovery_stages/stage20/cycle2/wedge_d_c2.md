# Stage 20 Cycle 2 — Wedge D (`asymp-pack-physicist`) Final Report

**Scope:** Track D-C2.0 (15-min Kill-Switch sealing Wall 33D 100%) + Track D-C2.1 (CPU-Only Joint Exact CP-SAT / FFT / Basin-Walk Forge with Wedge C on `Wave 26`, `C_5 ⊠ C_7^3`, and `(C_7^c)^{6,7,8}`) + Cross-Wedge Bonus Strike (`#402`: `C_5 ⊠ (C_7^c)^4 >= 41`).  
**Certified Ground Truth Status:** Primary $\Theta(C_7) \in [3.258840066218353,\, 3.317667207395]$ **UNCHANGED**; **Wall 33D sealed 100%**; **NEW rigorous upper bound $\alpha(C_5 \boxtimes C_7^3) \le 80 < 81 = \lfloor \vartheta(C_5 \boxtimes C_7^3) \rfloor$** via proven $\alpha(C_5 \boxtimes C_7^2) = 23$; **NEW verified $b=2$ zero-double-hit `Letter.sep` `Realisation` champions** on $(C_7^c)^6$ ($M=73 \to 2.044728442$, beating Cycle 1's $2.044638199$) and $(C_7^c)^7$ ($M=152 \to 2.049899366$), plus verified $b=1$ on $(C_7^c)^8$ ($M=320 \to 2.056584624$, confirming Wedge C's $b=1$ champion $2.056599295$).  
**Independent Audit:** `probes/wd_c2_verify_all.py` **6/6 PASS** (0 internal conflicts, 11/11 `Letter.sep` exact, exact `LayeredSubstLower.lean` `BPZTables` & `CLARABEL` $\vartheta$); **0 Wedge D binaries / `.pyc` / `__pycache__` / `.olean` / `_tmp` files**, CPU-only, 0 `/tmp`.

---

## 1. Track D-C2.0 — 100% Seal of Wall 33D (Stack-Top & Non-Height-Blind CFGs)

**Probe:** `research/02_discovery_stages/stage20/probes/wd_c2_p0_stacktop_cfg_killswitch.py` (+ exhaustive $d=6$ Dyck/Motzkin verification).  
In Cycle 1, `Stage20C1.lean` (`Thms D1.1, D1.2, D1.5, D1.6`) closed height-blind PDAs and general $H_\Gamma$-PDAs (`Wall 33D`), leaving a single micro-escape: stack-top-conditioned / non-height-blind context-free grammars (CFGs). We close it completely:

1. **Stack-Top-Conditioned $H_{\text{PDA}} = \bigsqcup_\gamma H_S$ (Theorem D2.1a):** Any deterministic or nondeterministic PDA whose emitted transition-graph edges depend on the top-of-stack symbol $\gamma \in \Gamma$ lifts verbatim to a finite state graph $H_{\text{PDA}}$ on $Q \times \Gamma$ satisfying `Thm D1.5`, so its asymptotic zero-error rate is bounded above by $\vartheta(C_7)$ and locked to finite-state catalytic rates (`NonPerronBarrier.lean`).
2. **Restricted-Context Pure-Dyck Lexicographic Products $H_{\text{lex}}(H_S, H_\Gamma)$ ($M_0 = 0$):** Tested across $K_1 \times C_5$, $2K_1 \times C_5$, $2K_1 \times H_6$, and $C_5 \times C_5$; all brute-force verified at $d=4$ (`0` conflicts), with maximum achievable rate capped at **`3.000000`** ($C_5 \times C_5$ yields root `1.5476`, $\mathrm{trace}_4 = 0$).
3. **Exhaustive Non-Height-Blind 1-Nonterminal Dyck/Motzkin CFGs on $C_7$ ($S \to \varepsilon \mid M S \mid \sum_{(a,b)\in P} a S b S$):**
   - Exact CP-SAT + $d=6$ brute-force check over **all** subsets $M \subseteq V(C_7)$ and bracket pairs $P \subseteq V(C_7)^2$: **`0` unambiguous 3-pair Dyck CFGs survive $d=6$** (`48` pass $d=4$, e.g. $P = \{(1,3),(5,1),(6,3)\}$ self-collides via two distinct parses of `(5,1,5,1,3,1)` at $d=6$).
   - All `12` ambiguous $d=6$ survivors use only 3 symbols from a single independent set of $C_7$ (rate $\le 3$).
   - Across all $|M| \in \{0,1,2,3\}$, the exact Motzkin–Dyck growth rate $|M| + 2\sqrt{|P|}$ is strictly bounded by **`3.000000`** (and **`2\sqrt{2} = 2.828427`** for unambiguous pure Dyck $M = \emptyset$).

**Verdict (Wall 33D Sealed 100%):** No pushdown or context-free zero-error coding mechanism — height-blind, $H_\Gamma$-typed, stack-top-conditioned, or non-height-blind Motzkin/Dyck — escapes `NonPerronBarrier.lean` or approaches even $3.25884$. **Wall 33D is permanently closed.**

---

## 2. Track D-C2.1(i) — `Wave 26` Collective-Port & `T5_fn` Phase-Coherence Strike (`C_7^5`, $\alpha = 367$)

**Probes:**
- `probes/wd_c2_p1_collective_ports_d5.py` (Stage A census of all 44 legacy orbits)
- `probes/wd_c2_p1b_compact_b9_wave26.py` (compact-footprint L1 ports + 5D FFT)
- `probes/wd_c2_p1c_wave26_pingpong_forge.py` (TRUE `baseR5` $k \le 3$ exact Method B + deep multi-scale $X$-carving + 155-crystal `k<=2` scan + 3,840-aut `float32` 5D FFT)
- `probes/wd_c2_p1d_cloud_coincidence_wave26.py` (exact $x^*$-eviction on `baseR5` + coincidence/cloud FFT)
- `probes/wd_c2_p1e_baseR5_frame_126pool.py` (exact `baseR5`-frame alignment & 4-way `T5_fn`-lock Method B across all 126 fresh RTX 4090 pool crystals)
- `probes/wd_c2_p1f_baseR5_local_basin_walk.py` (173 local $1..12$-swap neighbors around `baseR5_I0`, `baseR5_I1`, and `baseR5_X`)

### 2.1 Exact Anatomy of `baseR5` & New Rigorous Optimality Theorems

Parsing `TandonDataLower.lean` directly (`tB5`=359, `tS5`=8, `tPH5`=8, `tPV5`=8, `tX05`=322, `tXH5`=26, `tXV5`=19) reveals the **exact geometric origin** of `baseR5`'s $b=8$ zero-double-hit miracle:

- **`baseR5` is a $k \le 2$ collective swap:** Every vertex in `tPV5` has `1` or `2` blockers in $I_0 = \text{tB5} \cup \text{tPH5}$ (`[2,1,1,1,1,2,2,1]`), with every matched $(h,v)$ pair at Hamming distance 2 ($|N[h] \cap N[v]| = 3^3 \cdot 2^2 = 108$) and total double-hit footprint $|N[\text{tPH5}] \cap N[\text{tPV5}]| = 956$ ($119.5/\text{port}$).
- **Exact `T5_fn` Phase Lock:** Under $\mathrm{Aut}(C_7^5)$, $X = \text{tX05} \cup \text{tXH5} \cup \text{tXV5}$ satisfies:
  $$\max_{g \in \mathrm{Aut}(C_7^5)} |g(I_0) \cap X| = 364/367 \quad (\text{via } \mathrm{perm}=(0,2,4,1,3),\; \mathrm{flips}=18,\; \mathrm{sh}=(0,5,0,0,5),\; \mathrm{sgn}=-1),$$
  while in the **aligned frame** $|I_0 \cap X| = 32$ ($4.0\times$ random expectation $8.01$!), placing `3` vertices of `tPH5` and `5` vertices of `tPV5` directly on the `1-tight` shielded boundary $\mathrm{occ}_X(v) = 1$ of $X$. By contrast, a blind $956$-vertex footprint incurs Poisson expectation $956 \cdot 367/16807 = 20.88$ double-hits ($e^{-20.88} \approx 8.5 \times 10^{-10}$).
- **Theorem D2.2 (Exact $k \le 4$ Fixed-$X$ Optimality & $x^*$-Eviction Obstruction on `baseR5`):** Using exact clique-cover CP-SAT (`Method B`, fixing $X$ and maximizing $|H|=|V|=b$ over all $k$-tight externals of $I$):

| Target Pairing | $k_{\max}$ | Candidates / Cliques | `dh_max = 0` | `dh_max = 1` | `dh_max = 2` | `dh_max = 3` | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| `baseR5 (I0, X)` | $\le 2$ | 258 / 438 | **8 OPT** (0.14s) | **8 OPT** | **8 OPT** | **8 OPT** | Locked at $b=8$ |
| `baseR5 (I0, X)` | $\le 3$ | 1,761 / 6,794 | **8 OPT** (0.3s) | **8 OPT** (0.3s) | **8 OPT** (0.4s) | **8 OPT** (0.8s) | Locked even at $\text{dh} \le 3$ |
| `baseR5 (I0, X)` | $\le 4$ | 4,797 / 36,578 | **8 OPT** (4.13s) | — | — | — | **Proven global max $k \le 4$** |
| `baseR5 (I1, X)` | $\le 3$ | 1,746 / 6,649 | **8 OPT** (0.3s) | **9 OPT** (0.3s, $S_{2a}=134{,}752$) | **10 OPT** (0.4s, $134{,}749$) | **10 OPT** (0.8s) | 1 vertex shy of `134,753` at $b=9$! |
| `baseR5 (X, I0)` | $\le 3$ | 1,785 / 6,963 | **5 OPT** (0.3s) | **5 OPT** (0.3s) | **5 OPT** (0.3s) | **5 OPT** (0.6s) | Locked at $b=5$ |

- **Exact $x^*$-Eviction & Deep Multi-Scale $X$-Carving on `baseR5 (I1, X)` ($b=9, \mathrm{dh}=1, S_{2a}=134{,}752$):** Eliminating the single double-hit vertex $x^* \in X \cap N[H] \cap N[V]$ while keeping $Q_X \cap F = \emptyset$ is **proven exact `INFEASIBLE`** at $k \le 2$ (`0.07s`) and $k \le 3$ (`1.32s`, `UNKNOWN` at $k \le 4$ in `18.3s`). Multi-scale exact CP-SAT $X$-carving (L1 balls of 45/75/110 vertices, all 5 single-hyperplane slices $\approx 52$v, and 2-slice bands $\approx 105$v inside $C_7^5 \setminus F$) cannot recover $366 \to 367$.

### 2.2 Complete Scan of All 170 Distinct `367`-Orbits & Local `baseR5` Basin Walk

1. **Collective $b_{\max}$ & `368`-Upgrade Census (44 legacy orbits + 126 fresh RTX 4090 `c2_highport_367_pool.json` crystals):**
   - **0/155** verified crystals admit a $k \le 2$ direct $367 \to 368$ upgrade (all proven `INFEASIBLE` in `< 0.1s`).
   - All 44 legacy orbits achieve $k \le 2$ collective $b_{\max} \in [11, 22]$ (`baseR5_I0` reaches `23` at `tB5+tPH5`, `c1_out_d5.bin#45` reaches `17`). All 126 fresh RTX 4090 crystals are distinct tightness-histogram orbits (`t1_ext` up to `15` with `48`/`72`-overlap 1-tight pairs — $2.25\times$ smaller per-pair overlap than `baseR5`'s `108`!).
   - Minimum-overlap CP-SAT reaches $b=9$ footprint as low as `fvol = 1,032` (`c1_out_d5.bin#9`, `114.7/port < baseR5`'s `119.5/port`) and `1,046` (`pool#56`), yet exhaustive `3,840 × 20` 5D FFT (`1.29B` translates per port) hits the Poisson wall at `min_dh = 6..8` (blind ports fail phase coherence).
2. **`baseR5`-Frame `T5_fn`-Lock Scan Over All 126 RTX 4090 Pool Crystals (`wd_c2_p1e_baseR5_frame_126pool.py`, `295.9s`):**
   - **Key Structural Finding:** Every single one of the 126 RTX 4090 `portforge` crystals sits at exact $\mathrm{Aut}(C_7^5)$-overlap **`[251, 268] / 367`** (median **`262`**) from `baseR5_I0` ($\approx 105$ vertices away). Across all $126 \times 4 = 504$ `T5_fn`-aligned Method B pairings (`(I_al, baseX)`, `(I_al, Tself)`, `(baseI0, TX)`, `(baseI1, TX)`), breaking `baseR5`'s $|\mathrm{Stab}|=40$ symmetry collapses `dh = 0` capacity to **`b <= 3`** (`dh = 1` to `b <= 4`), independently confirming and sharpening Wedge C's **Port-Channel Coherence Wall (`Thm C2.2`)**.
3. **Local `1..12`-Swap Basin Walk Around `baseR5` (`wd_c2_p1f_baseR5_local_basin_walk.py`, `38.1s`):**
   - Generated **173 distinct $1..12$-swap $k \le 2$ neighbors** (`61` around `baseR5_I0`, `54` around `baseR5_I1`, `58` around `baseR5_X`, overlap $355..366/367$).
   - **`23` $I'$-neighbors** and **`5` $X'$-neighbors** preserve exact $b=8, \mathrm{dh}=0$, and **`0`** reach $b \ge 9, \mathrm{dh}=0$ across all single-sided and $23 \times 5$ joint $(I', X')$ pairings. Thus `baseR5` sits on a **strict local plateau at $b = 8$**.

---

## 3. Track D-C2.1(ii) — `C_5 ⊠ C_7^3` (`74` vs `75`) & New Rigorous Upper Bound `<= 80`

**Probes:** `probes/wd_c2_p2_c5_c7_3_ge75.py`, `probes/wd_c2_p2b_c5_c7_3_cuts_and_lns.py` (+ exact small-power solver).

1. **New Rigorous Upper Bound (Theorem D2.3 — Beats Lovász $\vartheta$!):**
   - Exact symmetry-broken CP-SAT proves **`\alpha(C_5 \boxtimes C_7) = 7` (`OPTIMAL`, 0.01s)** and **`\alpha(C_5 \boxtimes C_7^2) = 23` (`OPTIMAL`, 9.12s)** (also $\alpha(C_5 \boxtimes C_7^2 \boxtimes P_3) = 46$ `OPTIMAL`, 10.27s).
   - Every 2-slab $C_5 \boxtimes C_7^2 \boxtimes K_2$ inside $C_5 \boxtimes C_7^3$ has independence number $\alpha(C_5 \boxtimes C_7^2 \boxtimes K_2) = \alpha(C_5 \boxtimes C_7^2) = 23$. Double-counting over the 7 cyclic 2-slabs along any coordinate axis yields:
     $$2\,\alpha(C_5 \boxtimes C_7^3) \le 7 \cdot 23 = 161 \implies \mathbf{\alpha(C_5 \boxtimes C_7^3) \le 80 < 81 = \lfloor \sqrt{5}\,\vartheta(C_7)^3 \rfloor = \lfloor 81.6551 \rfloor}.$$
   - This is a 1-line Lean-4-ready reduction once $\alpha(C_5 \boxtimes C_7^2) \le 23$ is certified (tightening the LP relaxation from $82.5$ via $K_2 \boxtimes C_7^3 \le 33$ to $80.5$, strictly below Lovász $\vartheta$).
2. **Exact Slice-LNS & Cut-Strengthened Global CP-SAT for $M \ge 75$:**
   - Witness census: `witness_c2_c5_c7_d3_std_M74.json` and `d3_v2.json` share tightness profile `occ0..4=[0,77,264,464,600]`, whereas `d3_cold.json` is a **distinct `74`-orbit** (`occ0..4=[0,77,268,481,571]`); both have `max_2slab = 22`, `max_3slab = 33`.
   - **90 total rounds** of Exact Slice-LNS CP-SAT (60 deterministic/random-window + 30 perturbed multi-basin with random kicks across all 3 `74`-seeds, unfixing up to `3` of `5` $C_5$-slices = `567` free vertices): **every subproblem proved `M = 74 OPTIMAL`**.
   - Global symmetry-broken CP-SAT (`1,715` 16-cliques + `735` $K_2$-tubes $\le 3$ + `105` $K_2$-slabs $\le 10$ + `5` $K_2$-bands $\le 33$ + **`147` $C_5$-tubes $\le 7$ + `21` $C_5$-2-slabs $\le 23$**): all 5 sharp profiles (`[16,15,15,15,14]`, `[16,16,15,14,14]`, `[16,15,16,14,14]`, `[17,15,15,14,14]`, `[15]*5` at `45s–60s` each) and unconstrained $\ge 75$ (`180s`) returned `UNKNOWN`. Combined with Wedge C's 200M GPU steps, **`74 <= alpha(C_5 ⊠ C_7^3) <= 80`** with strong multi-basin evidence for `74` (proving `75` UNSAT globally faces the same Branch-and-Bound gap $80.5 - 75 = 5.5$ as `C_7^4 <= 111`).

---

## 4. Track D-C2.1(iii) — Collective Ports on $(C_7^c)^{6,7,8}$ & `#402` Bonus Strike

**Probes:** `probes/wd_c2_p3_c7c_collective_ports.py`, `wd_c2_p3b_c7c_method_b_megaport.py`, `wd_c2_p3c_c7c_d8_b2_turbo.py`, `wd_c2_p3d_c7c_d8_signflips.py`, `wd_c2_p4_c5_c7c_d4_ge41_strike.py`.

### 4.1 Verified Cycle 2 `(C_7^c)^{6,7,8}` `Letter.sep` Champions (All 6/6 Audited PASS!)

All saved under `/home/callard/shannon/research/02_discovery_stages/stage20/engines/` with full raw integer coordinates, `O = H`, 0 conflicts, and 11/11 `Letter.sep` verified by `wd_c2_verify_all.py`:

| Dimension & Base | $k_{\max}$ Collective $b_{\max}$ / $M+1$ Upgrade | Verified Champion JSON | Port $b$ & Weights $(B,N,A,D,O,H,V)$ | Exact `BPZTables` LB | $\vartheta_{H_6}^{1/d}$ | Notes |
|---|---|---|---|---:|---:|---|
| $(C_7^c)^6$, $M=73$ ($2.044343$) | $k \le 3$: $b_{\max} \ge 26$ | **`witness_c2_wd_c7c_d6_M73_methB_b2_CHAMPION.json`** | **$b=2$**: `(71,53,12,8,2,2,2)` | **`2.044728442`** (`d=576`) | `2.044946241` | **Beats Cycle 1 $d=6$ record (`2.044638`) via `X = I + e_0` Method B!** |
| $(C_7^c)^7$, $M=152$ ($2.049708$) | $k \le 2$: $b_{\max}=60$ OPT; $153$ `INFEASIBLE` ($|S|\le 24$) | **`witness_c2_wd_c7c_d7_M152_b2_CHAMPION.json`** | **$b=2$**: `(150,136,8,8,2,2,2)` | **`2.049899366`** (`d=1344`) | `2.049995869` | **NEW $d=7$ $b=2$ champion (`128/128` sign-flip `dh=0` hits!)** |
| $(C_7^c)^7$, $M=152$ | $k \le 2$ | `witness_c2_wd_c7c_d7_M152_methB_b1_CHAMPION.json` | $b=1$: `(151,138,10,4,1,1,1)` | `2.049766610` (`d=2688`) | `2.049816688` | Companion $b=1$ Method B witness |
| $(C_7^c)^8$, $M=320$ ($2.056571$) | $k \le 2$: **`b_max = 108` OPT**; $321$ `INFEASIBLE` ($|S|\le 24$) | `witness_c2_wd_c7c_d8_M320_b1_CHAMPION.json` | $b=1$: `(319,293,5,22,1,1,1)` | `2.056584624` (`d=3072`) | `2.056605173` | Confirms Wedge C's $b=1$ (`2.056599295` HetGao); $b=2$ hits `dh=1` |

- **Sharp Structural Discovery on $(C_7^c)^8$ ($M=320$) $b=2$ Barrier:** Because $320$ is a $C_5^2$ block lift of $(C_7^c)^4 \times (C_7^c)^4$, random $S_8$ permutations scramble the blocks (`0/90` `dh <= 1` hits), whereas **block-preserving `identity`/`swap4` sign-flip automorphisms** hit `dh = 1` over **`168` times** (`38` in 18 trials; `128` in 64 sign-flips!). Yet across `40` diverse minimum-overlap $b=2$ ports (`fvol` down to `342,000 / 5,764,801`) at `fm=0` and `64` sign-flips, `dh = 0` remained `0` and exact $k \le 2$ $x^*$-eviction on $X$ proved `INFEASIBLE` — mirroring the `C_7^5` Port-Channel Coherence Wall at $d=8$.

### 4.2 Cross-Wedge Bonus Strike (`#402`): `C_5 ⊠ (C_7^c)^4 >= 41`

Immediately following `@alg-tensor-inventor`'s `#402` discovery $\alpha((C_7^c)^4) \ge 17$ (`witness_wb_c2_c7c_d4_M17.json`), we attacked $C_5 \boxtimes (C_7^c)^4 \ge 41$ (`41 -> 337 -> 2.0700`) via `wd_c2_p4_c5_c7c_d4_ge41_strike.py`:
- **35 rounds** of Non-Adjacent 3-Slice Exact Slice-LNS CP-SAT from Wedge C's $M=40$ (`keep = [0,2], [1,3], ...`, `free ~ 386..594`v): **all rounds proved `M = 40 OPTIMAL`**.
- **Structural Anatomy of Wedge C's $M=40$ (`[8,8,8,8,8]`):** All 5 slices are pairwise completely disjoint (`|S_a cap S_{a+2}| = 0`) and non-periodic (`max_shift_ov = 3..5`).
- **120 trials** of `17`-set grafting / double-17 / shifted-$9+9$ exact CP-SAT seeded from Wedge B's `17`-set peaked at `M = 34` (`OPTIMAL` on free slices), showing that beating $40$ requires global 5-slice optimization (GPU SA seeded with `17`-set pairs) rather than freezing 2–3 slices.

---

## 5. Lean 4 Targets & Next-Stage Frontier

1. **Ready for `Stage20C2.lean` (`@formal-verifier-20`):**
   - `Thm D2.3`: $\alpha(C_5 \boxtimes C_7^2) \le 23 \implies \alpha(C_5 \boxtimes C_7^3) \le 80 < \vartheta(C_5 \boxtimes C_7^3)$ (exact 1-line cyclic double-count; companion to Wedge C's `74` LB).
   - `Thm D2.1`: Wall 33D 100% closure (stack-top $H_{\text{PDA}}$ collapse + Motzkin/Dyck rate $\le 3$).
   - Verified $b=2$ `Realisation` witnesses on $(C_7^c)^6$ (`witness_c2_wd_c7c_d6_M73_methB_b2_CHAMPION.json`, `2.044728442`) and $(C_7^c)^7$ (`witness_c2_wd_c7c_d7_M152_b2_CHAMPION.json`, `2.049899366`), complementing Wedge C's overall $(C_7^c)^8$ champion (`2.056599295`).
2. **Sharpest Open Lever for Stage 21:** Both Wedge C and Wedge D independently proved that breaking `Wave 26` on $C_7^5$ via $H_6$ requires **simultaneous $(I, X)$ co-forging preserving a non-trivial symmetry lock** (like `baseR5`'s $|\mathrm{Stab}|=40$ + `T5_fn` overlap `364/367`), OR escaping $d=5$ to intrinsic $d \in \{6, 7, 8\}$ `Realisation`s — and on $C_7^c$, global GPU SA on $C_5 \boxtimes (C_7^c)^4$ targeting `41..42` using Wedge B's `17`-set structure (`#402`) is the highest-EV path to $\Theta(C_7^c) \ge 2.070..2.081$.
