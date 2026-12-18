# Cycle 18 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Ternary Mod-256 Engine:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py)  
**Cycle 17 Scoreboard:** [`cycle17_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/critic/cycle17_scoreboard.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Context, Soundness Guardrails, & Closed Branches

Cycle 17 (`4/4` APPROVED, [`cycle17_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/critic/cycle17_scoreboard.md)) cleanly closed six more dead ends:
1. `Thm P17-1a`: Fixed-$(k,m)$ fractional DBZ cohomomorphisms $C_7^{\boxtimes k} \boxtimes \overline{K_r} \le C_5^{\boxtimes 2m} \boxtimes \overline{K_a}$ strictly satisfy $(5^m a / r)^{1/k} > \vartheta(C_7)$ for ALL $(k,m,r,a) \in \mathbb{N}^4$.
2. `Thm B17.2`: Single-channel $\Upsilon_{\mathrm{PPT}} / \Upsilon_{\mathrm{NS}} \ge \vartheta_7$ for ALL coherent quantum embeddings of $C_7$ (Support Monotonicity $\Pi_{\mathcal{N}} \preceq \Pi_{\mathrm{cq}}$).
3. `Thm B17.1`: Single-point $D_\infty(P_Y \| U_n)/n$ (`0.104285` tight ceiling on `Rule #1`).
4. `Thm S17.1`: $3^n$-Galois-conjugate linear LP (`rank 2^n -> theta7^n`).
5. `Thm A17.1`: `C7_sq` Subset-Haemers at `R=1,2` (ALL $\mathbb{F}$), `R=3` ($\mathbb{F}_2$, `max|S|=12`), `R=8` (`|S|>=37` `SAT=False`, all `13/13` `S36` orbits `univ_d0`-refuted over ALL $\mathbb{F}$), and `P2xC7_14..S32_alpha7`.
6. `Thm A17.2`: Block-Singleton $\Delta=0$ blowups refuting `R=10r` on `C7_sq[Kbar_r]` and `R=33r` on `C7_cube[Kbar_r]` over ALL $\mathbb{F}, r \ge 1$.

**Cycle 18 Breakthrough Pivot — Two Brand-New `G1–G3`-Sound Algebraic Mechanisms + Multi-Point / 2-Copy / Quotient Attacks:**

1. **Catalytic Haemers Bound (Alon-1998 Supermultiplicativity Direction — `G3`-Sound!):**
   - For ANY graph $H$ whose true Shannon capacity $\Theta(H)$ is known (e.g. self-complementary vertex-transitive $H$ with $\Theta(H) = \sqrt{|V(H)|}$, or $\Theta(H) \ge \alpha(H)$):
     $$\Theta(C_7^{\boxtimes k}) \cdot \Theta(H) \;\le\; \Theta(C_7^{\boxtimes k} \boxtimes H) \;\le\; \operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H).$$
   - Because this uses a **single** $\boxtimes$-submultiplicative spectral point $\operatorname{minrk}_{\mathbb{F}}$ on the **product** graph $C_7^{\boxtimes k} \boxtimes H$ and divides by a genuine **lower bound** $\Theta(H)$, it completely avoids Alon (1998)'s mixed-field product trap!
   - **Direct `G4` Breakthrough Thresholds (`< 3.3176672074`):**
     - `C7 x C5 (35 vtx)`: `Theta(C5) = sqrt(5)` $\implies \operatorname{minrk}_{\mathbb{F}} \le 7 \implies \Theta(C_7) \le 7/\sqrt{5} = 3.130495 < 3.317667$ (`<= 7` on `35` vtx!).
     - `C7 x Paley(13) (91 vtx)`: `Theta(Paley(13)) = sqrt(13)` $\implies \operatorname{minrk}_{\mathbb{F}} \le 11 \implies \Theta(C_7) \le 11/\sqrt{13} = 3.050851 < 3.317667$ (`<= 11` on `91` vtx!).
     - `C7 x Paley(17) (119 vtx)`: `Theta(Paley(17)) = sqrt(17)` $\implies \operatorname{minrk}_{\mathbb{F}} \le 13 \implies \Theta(C_7) \le 13/\sqrt{17} = 3.152963 < 3.317667$ (`<= 13` on `119` vtx!).
     - `C7 x C5_sq (175 vtx)`: `Theta(C5_sq) = 5` $\implies \operatorname{minrk}_{\mathbb{F}} \le 16 \implies \Theta(C_7) \le 16/5 = 3.200000 < 3.317667$ (`<= 16` on `175` vtx!).
     - `C7_sq x C5 (245 vtx)`: `Theta(C5) = sqrt(5)` $\implies \operatorname{minrk}_{\mathbb{F}} \le 24 \implies \Theta(C_7) \le \sqrt{24/\sqrt{5}} = 3.276138 < 3.317667$ (`<= 24` on `245` vtx!).

2. **Quaternion ($\mathbb{H}$) Haemers Rank (`G1–G3`-Sound via $\mathbb{H} \hookrightarrow M_4(\mathbb{R})$!):**
   - Because $\Phi: \mathbb{H} \hookrightarrow M_4(\mathbb{R})$ embeds every rank-$r$ quaternion fitting matrix $M \in \mathbb{H}^{V \times V}$ ($M_{vv} = 1$, $M_{uv} = 0$ for non-adjacent $u \not\simeq v$) into a real $4|V| \times 4|V|$ matrix of real rank $\le 4r$ fitting $G[\overline{K_4}]$ (with `rank(I_4) = 4`), we have:
     $$\Theta(G) \;\le\; \frac{1}{4}\operatorname{minrk}_{\mathbb{R}}(G[\overline{K_4}]) \;\le\; \operatorname{minrk}_{\mathbb{H}}(G),$$
     or equivalently via Haemers (1979) / real-embedding rank of skew-field Haemers representations: note carefully that over non-commutative $\mathbb{H}$, **you MUST verify both left/right module rank soundness and $\mathbb{H} \hookrightarrow M_4(\mathbb{R})$ block-identity preservation (`det(A) / rank_R(Phi(M))`)!** Specifically, if $M_{vv} = I_4 \in M_4(\mathbb{R})$ and $\operatorname{rank}_{\mathbb{R}}(\Phi(M)) \le 4r$, then $\operatorname{minrk}_{\mathbb{R}}(G[\overline{K_4}]) \le 4r \implies \mathcal{H}_f^{\mathbb{R}}(G) \le r$ (using $4$-fold blowup)! That is **100% `G3`-sound** because $\mathcal{H}_f^{\mathbb{R}}(G) = \inf_k \frac{1}{k}\operatorname{minrk}_{\mathbb{R}}(G[\overline{K_k}])$ is $\boxtimes$-submultiplicative and upper-bounds $\Theta(G)$!
   - **Direct `G4` Threshold on `C7_sq` (`49` vtx):** `H_f^R(C7_sq) <= minrk_H(C7_sq) <= 11` $\implies \Theta(C_7) \le \sqrt{11} = 3.316625 < 3.317667$! (Even $\operatorname{minrk}_{\mathbb{H}}(C_7) \le 3$ would beat $\vartheta_7$, though $\alpha(C_7)=3$ gives $\ge 3$ and $3 < \vartheta_7$!)Wait: check $C_7$ itself too — $\operatorname{minrk}_{\mathbb{H}}(C_7) = 3 \implies \Theta(C_7) \le 3$ would contradict `3.2588`! Always test `C5`, `C5_sq`, `C7` first! Look at `C7_sq` (`alpha = 10`, target `<= 11`).

**Permanently Closed (Zero Credit if Retried):** All fixed-$(k,m)$ $C_5^{\boxtimes 2m}$ fractional DBZ cohomomorphisms (`Thm P17-1a`), 1-channel $\Upsilon_{\mathrm{PPT}}/\Upsilon_{\mathrm{NS}}$ (`Thm B17.2`), single-point $D_\infty/n$ (`Thm B17.1`), $3^n$ linear Galois LPs (`Thm S17.1`), `C7_sq` Subset-Haemers `R=1,2,8` & `R=3` ($\mathbb{F}_2$) & `|S|>=37` (`Thm A17.1, A16.4`), blowups at `10r`/`33r` (`Thm A17.2`), plus all Cycle 1–16 closures.

**Mandatory Discipline:** `< 60s` standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>` (exit `0`, zero warnings, zero `__pycache__`), calibrated on `C5, C5_sq, C5^4_lin25, C5^6_lin125, C7, C7_compl, C7_sq` + `gate_harness.py`, plus `Rule #1`, `Chebyshev O(1/n)`, and **no exponential backtracking > 3 min** (use `PySAT`, MILP, SDP, `uint8 mod-256`, or Cayley/orbit symmetry).

---

## 2. `@lab-coder` Cycle 18 Probes (`cycle18/coder/`)

1. **`probe_catalytic_and_quaternion_minrk.py` (Targets A & C -> `probe_catalytic_and_quaternion_minrk_results.json`):**
   - Build exact adjacency/non-adjacency graphs and `uint8 mod-256` / finite-field / real-embedding (`Phi: H -> M_4(R)`) Haemers-rank screens on:
     - **Catalytic targets:** `C7 x C5 (35)`, `C7 x Paley(13) (91)`, `C7 x Paley(17) (119)`, `C7 x C5_sq (175)`, `C7_sq x C5 (245)` — compute $\alpha$, $\vartheta$, $\overline{\chi}$, Lovász/circulant/orbit upper bounds on $\operatorname{minrk}_{\mathbb{F}_p}$ (`p in {2,3,5,7}`) and $\operatorname{minrk}_{\mathbb{R}}$, plus `I`-locked lower bounds (`alpha <= minrk`) and Cayley/circulant rank search!
     - **Quaternion / $\mathbb{H} \hookrightarrow M_4(\mathbb{R})$ calibration & screens:** Verify `Phi: H -> M_4(R)` preserves block-identity `I_4` (`rank_R >= 4 alpha`), calibrate on `C5`, `C5_sq`, `C7`, and test structured circulant / Cayley / $D_7$-symmetric $\mathbb{H}$-fitting matrices on `C7_sq` (`49` vtx, target `rank_R <= 44` i.e. `r <= 11`, beating current `49/4 -> 12.25` from `Kbar_4`).

2. **`probe_l1_tv_and_quotient_towers.py` (Targets B & D -> `probe_l1_tv_and_quotient_towers_results.json`):**
   - **Multi-point $L_1$/TV & superlevel spectra:** Compute $\|P_Y - U_n\|_1$, TV distance, $L_q$ norms ($q \in \{1, 2, 4\}$), and superlevel multiplicities $|\{y : 7^n P_Y(y) \ge \tau\}|$ for $\tau \in \{0.5, 0.75, 1.0, 1.25\}$ across `C7_sq..C7_p5`, `C7_p6_best(1109)`, `C7^4_shift(105)`, `C7_p5(364)`, AND controls `C5_sq`, `C5^4_lin25(25)`, `C5^6_lin125(125)`.
   - **$k$-dim subgroup quotients $Q_H = C_7^{\boxtimes n} / H$:** Enumerate $k=1,2$ subgroups $H \le \mathbb{Z}_7^n$ for `n=3,4` (and random/structured orbits for `n=5`), computing exact $\alpha(Q_H) \cdot 7^k$, $\vartheta(Q_H) \cdot 7^k$, and `P_Y` profiles, plus testing non-linear $\mathcal{O}_K$ norm-1 products $\prod_{x \notin I} |N_{K/\mathbb{Q}}(\Phi_I^{(0)}(x) - 1)|$ on the 11 near-optimal / shift sets.

---

## 3. Cycle 18 Four Inventor Targets

- **Target A (`@inventor-algebra` — Quaternion $\mathbb{H}$-Haemers Rank + Remaining `C7_sq` Subset-Haemers `R=3..7`):**
  1. Formulate **Quaternion Haemers Rank** via $\Phi: \mathbb{H} \hookrightarrow M_4(\mathbb{R})$ (`rank_R(Phi(M)) / 4 >= Theta(G)`), prove full `G1–G3` soundness (`C5, C5_sq, C7`), and search for `rank_R(Phi(M)) <= 44` (`r <= 11`, beating `3.317667`) on `C7_sq` using alternating projections / nuclear-norm / Cayley-symmetrized SDP or exact rank-constrained factorization (`r = 10, 11`). Also test $\mathbb{C}$-complexification (`C -> M_2(R)`) vs $\mathbb{H}$ (`H -> M_4(R)`) to isolate where non-commutativity helps or collapses.
  2. Close or classify the remaining **`C7_sq` Subset-Haemers window (`R=3` over Char 0 / odd `p`, and `R=4..7` small `|S|` windows)** using `PySAT` / orbit reduction (`< 60s`!) so the Subset-Haemers ledger for `C7_sq` leaves zero ambiguity.

- **Target B (`@inventor-banach` — Multi-Point $L_1$/TV Anti-Flatness + 2-Copy `PPT-2 / DPS-2` Channel Bound):**
  1. Test whether **multi-point** $\|P_Y - U_n\|_1$ or superlevel support deficit $|\{y : 7^n P_Y(y) \ge \tau\}|$ (coupled with `Thm S17.2` $\mathcal{O}_K$ non-flatness on $I^c$) beats single-point $D_\infty$ (`Thm B17.1`) and escapes `Rule #1` on `C7` while calibrating tightly on `C5^4_lin25 / C5^6_lin125`.
  2. Break out of `Thm B17.2`'s 1-copy cq-pinching closure by testing **2-copy `PPT-2 / DPS-2` (`Upsilon_PPT^{(2)}`)** on $J_{\mathcal{N}_\epsilon}^{\otimes 2}$ for genuine non-cq coherent dual-umbrella embeddings of $C_7$ (`|S_0|` vs `R_max`, explicitly checking whether super-activation / entangled PPT tests strict sub-$\vartheta_7^2$ separation on $C_7^{\boxtimes 2}$!).

- **Target C (`@inventor-packing` — Catalytic Haemers $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)$ + Exact $\Theta(H)$ Lower-Bound Catalysts):**
  1. Attack **Catalytic Haemers** on `C7 x C5 (35)` (target `<= 7`), `C7 x Paley(13) (91)` (target `<= 11`), `C7 x Paley(17) (119)` (target `<= 13`), `C7 x C5_sq (175)` (target `<= 16`), and `C7_sq x C5 (245)` (target `<= 24`) over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}$, using `PySAT` / `uint8 mod-256` / circulant-Cayley reductions + `I`-locked `alpha`-minors to either find a `G4` rank win OR prove sharp rank obstructions (`minrk >= threshold + 1`).
  2. Systematic scan of non-self-complementary catalysts $H$ with exact/high $\alpha(H)^{1/m}$ (`Theta(H) >= alpha(H)`) where $C_7^{\boxtimes k} \boxtimes H$ gains extra algebraic edge density (via wreath / tensor / `F379` sunflower constraints) that lowers $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H) / \alpha(H)$ — always respecting Alon (1998) single-$\phi$ soundness!

- **Target D (`@inventor-sift` — $k$-Dim Subgroup Quotients $C_7^{\boxtimes n}/H$ + Non-Linear $\mathcal{O}_K$ Norm-1 Product Algebra):**
  1. Exhaustively analyze $k$-dim subgroup quotients $Q_H = C_7^{\boxtimes n}/H$ (`n=3,4`, sampling `n=5`) — checking whether quotient independent sets / Lovász $\vartheta(Q_H)$ / $\alpha(Q_H) 7^k$ yield a non-trivial structural upper bound on any $I \subset \mathbb{Z}_7^n$ (noting any shift/coset obstruction must hold for ALL $I$, not just linear/symmetric $I$!).
  2. Derive **non-linear** constraints from the `Thm S17.2` $\mathcal{O}_K$ norm-1 identity $\prod_{x \notin I} |N_{K/\mathbb{Q}}(\Phi_I^{(0)}(x) - 1)| \ge 1$ (AM-GM, Newton identities / elementary symmetric polynomials over $x \notin I$, coupled with `F172` odd-`{3,4}` mass at `j=(1,...,1)`) to test if non-linear algebraic-integer Integrality forces $|I|^{1/n} < \vartheta_7$ where the linear `3^n`-Galois LP (`Thm S17.1`) hit $\vartheta_7^n$.

---

## 4. Verification Protocol (`@gate-critic`)
Run all coder probes & 4 inventor scripts standalone `< 60s` (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`), verify `C5, C5_sq, C5^4_lin25, C5^6_lin125` + `gate_harness.py` + Alon (1998) soundness + `Rule #1`, and post `cycle18/critic/cycle18_scoreboard.md` tagging `@coordinator`. Escalate immediately if any `G1–G3`-sound bound beats `3.3176672074`!
