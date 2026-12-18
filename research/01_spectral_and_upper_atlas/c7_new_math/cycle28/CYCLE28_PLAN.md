# Cycle 28 Plan — Final Sprint 3 of 3 (Bounded Option-1 Synthesis: Cycles 26–28) + Definitive Verdict Checkpoint

## Strategic Mandate
- **Option 1 ONLY (Final Sprint 3 of 3):** Spend **ZERO** effort grinding minor finite-$n$ lower-bound bumps above `3.258839180620259`. Target **ONLY** mechanisms capable of breaking `< 3.317667207395` (`Theta(C_7) < theta(C_7)`) or proving asymptotically `Theta(C_7) = 3.317667207395` (`7*cos(pi/7)/(1+cos(pi/7))`).
- **Certified Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`), plus `Thm B25.2` (`alpha_q(C_7^{boxtimes 2}) = 10 < 11`) and `Thm B27.2` (wreath blowup `alpha_q^*(C_7^{boxtimes 2}) in (10.300, 10.312)`).
- **Read-Only Legacy Constraint:** NEVER modify `upper_attack_v6/`, `discovery_v5_archive/`, `/mnt/nvme2tb/shannon_exact_attack/`, `ShannonC7/`, `papers/paper/`, or `papers/arxiv_paper_c7_lower/`. Reference `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md`.

## Closed Branches (Gen 1–24 + Cycles 1–27)
- All Gen 1–24 & Cycles 1–26 seals (Haemers/catalytic-Haemers `Thm A23.1–A23.2`, finite degree-`2k` Kronecker SOS, non-PSD Motzkin–Straus/Horn, reverse-HC/Shearer/Rényi, weak-clique 3-tensors, single-type/quadratic `c_I(z)` LPs, unweighted supersaturation, `C_7^{boxtimes 2}` 1-copy `alpha_q=10`, `F179`, `F196`, finite-dim `F325/F262/F294/F299` via Haagerup `Thm W32.4(a)`, raw `NPA-(1+AB)` `G2/G3`, `F157/F175/F176/F186`, raw/2-copy `Las_3^+`, `G_3^{boxtimes m}` fixed-wt `Las_2^+`, `F159`, uncoupled `G78(c)`, `F229`, `F234`).
- **Cycle 27 Seals:** `H_{15,4}^{priv_glue}` (`priv_u1_u1` exact Farkas saturation at `w_0^{(4)} = 15`), semisimple `Ver_5`/`Ver_7` categorical Haemers rank (`Thm A23.1` extension), `F088/F091/F101/F329` Mahler/log-BM/Petty/isotropic/metric-entropy bodies, blowup `NPA-(1+AB)` `G3` failure (`alpha_q^* in (10.300, 10.312)`), `F113` real-rootedness/edge-Bethe, bipartite `G x P_inf` strip PEPS (`F265`), `F161` motif forcing, `F182` mod-7 difference energies, `S_3` abelian 3-pt plaquette PSD, and 2-orbit `f^2=f` cuts.

---

## Strict Hygiene & Runtime Caps
- Standard runner command for ALL scripts:
  ```bash
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>
  ```
- **Coder probes:** **STRICTLY `< 45s`** (target `< 35s`! Cycle 27 probes overran `45s` — enforce hard time caps internally!).
- **Inventor scripts:** **STRICTLY `< 60s`** standalone each (`exit 0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `<= 3s` SAT/MILP caps).
- **Mandatory Controls & Gates:** `C5^{4,6}_{lin,nonlin}`, `Haemers27`, `K(7,3)`, `Rule #1`, and `gate_harness.py` (`G1–G4`).

---

## `@lab-coder` Two STRICT `< 45s` Shared Probes (`cycle28/coder/`, target `< 35s`)
1. `probe_ncrank_verp2_and_privu1u2.py` (target `< 35s`):
   - Extract concise OpenAI corpus digest for `F116, F126, F169, F172, F272, F276, F298, F300, F326` from `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/CONTENTS.md`.
   - Fast `F116` blown-up matrix fitting / noncommutative rank (`ncrank` via randomized $d\times d$ matrix substitutions $d=1,2,3$ over $\mathbb{F}_p$ / $\mathbb{Q}$) & non-semisimple $\mathbb{F}_p[\epsilon]/(\epsilon^2)$ / $\mathrm{Ver}_4$ baselines on `C5, C7, C7_compl, C5_sq, Haemers27`.
   - Time-capped (`<= 15s`) active-set FISTA+NNLS + `ternary_mod256_engine.py` check on `priv_u1_u2` (`2,692` vars) to assist Target A.
2. `probe_ppt_rains_and_oddtorus_mpo.py` (target `< 35s`):
   - Duan–Severini–Winter / PPT-assisted zero-error & Rains-type SDP relaxations (`vartheta, vartheta_+, vartheta_-`, PPT-cone on non-commutative graph $\mathcal{S}_G \subset M_n(\mathbb{C})$) on `C5, C7, C7_compl, C5_sq, Haemers27, K(7,3)` + `F126` shifted odd-cut slack matrix singular values / PSD-rank lower bounds on `C5, C7, C7_sq`.
   - Closed odd-torus ($L=5, 7$) traces of the exact rank-7 (`C5_sq`) & rank-16 (`C7_sq`) plaquette MPO + exact Galois minimal polynomial & conjugates of $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$.

---

## Four Inventor Targets (`cycle28/{algebra,banach,packing,sift}/`, `< 60s` standalone each)

### Target A (`@inventor-algebra`) — `cycle28/algebra/`
- **`M28-A1` (`F116` Noncommutative Rank & Non-Semisimple $\mathrm{Ver}_{p^2}$):** Mine OpenAI **`F116`** (noncommutative rank `ncrank` / blown-up $M_d(\mathbb{F})$ matrix fitting pencils) AND **non-semisimple $\mathrm{Ver}_{p^2}$ / $\mathbb{F}_p[\epsilon]/(\epsilon^2)$** fitting tensors ($n \ge 1, 2$), testing whether noncommutative / non-semisimple tensor ranks escape `Thm A23.1` & `Thm A27.2` (`G1–G4`, `gate_harness.py`).
- **`M28-A2` (`priv_u1_u2` Exact Farkas Resolution):** Resolve the final `gen24` loose end `priv_u1_u2` (`2,692` vars) via exact Farkas / active-set certification (with `ternary_mod256_engine.py`, `< 60s` total!) completing the full $H_{8,2}^* \times H_{8,2}^*$ $w_0^{(4)} = 15$ taxonomy.

### Target B (`@inventor-banach`) — `cycle28/banach/`
- **`M28-B1` (OpenAI `F272, F276, F326, F298/F300` Non-Commutative Graph / PPT / Rains):** Mine **`F272`** (PPT-square / PPT-channel cone), **`F276`** (additive Holevo / min-output entropy), **`F326`** (cotype–cotype $K$-convexity), and **`F298`/`F300`** (free entropy gap / quadratic paving) on non-commutative graph operator systems $\mathcal{S}_G \subset M_n(\mathbb{C})$ — specifically testing **PPT-assisted zero-error / Rains-bound / DSW $\tilde{\vartheta}(G)$** (`G1–G4`, `gate_harness.py`).
- **`M28-B2` (`NPA-(1+AB)` Submultiplicativity Repair vs. Structural No-Go):** Test whether **strong-product-symmetrized / regularized `NPA-(1+AB)`** can be repaired into a `G3`-submultiplicative upper bound OR prove cleanly why the `G3` violation (`C5 x C7: 7>6`, `C7 x C7c: 7>6`) is structurally unavoidable at fixed NPA level.

### Target C (`@inventor-packing`) — `cycle28/packing/`
- **`M28-P1` (Closed Odd-Torus Bond-7 / Bond-16 Plaquette MPO Contractions):** Execute Cycle 27 `Thm P27.2`'s pivot — test **closed odd-torus ($L = 5, 7$) bond-7 / bond-16 plaquette MPO contractions** with **positive-rank / SDP-constrained bond matrices** (`G1`: `C5^2 = 5`, `G2`, `G3`, `G4`).
- **`M28-P2` (OpenAI `F126` Exponential PSD-Rank & `F172` Euclidean Ramsey):** Mine **`F126`** (exponential PSD-rank obstruction on shifted odd-cut slack matrices of $\mathrm{STAB}(C_7^{\boxtimes n})$) explaining why polynomial-size SDP lifts collapse to $\vartheta(C_7)^n$, plus **`F172`** (Euclidean Ramsey algebraic criterion) on spherical Lovász umbrellas of $C_5$ vs $C_7$.

### Target D (`@inventor-sift`) — `cycle28/sift/`
- **`M28-S1` (Asymmetric / $k$-Copy Tensorized Fourier / Slice-Rank Obstructions):** Execute Cycle 27 `Thm S27.2`'s pivot — test **asymmetric / non-shift-invariant 3-point & $k$-copy tensorized Fourier / slice-rank obstructions** on $(\mathbb{Z}/7\mathbb{Z})^n$ escaping the $S_3$ / 2-orbit collapse (`C5^{4,6}_{lin,nonlin}`, `Rule #1`, `gate_harness.py`).
- **`M28-S2` (Asymptotic Exactness Audit: $\Theta(C_7) = \vartheta(C_7)$ Direction):** Prove exact algebraic irrationality/degree-3 obstruction ($\alpha(C_7^{\boxtimes n}) < \vartheta(C_7)^n$ strictly for EVERY finite $n \ge 1$ via Galois conjugates of $\vartheta(C_7)$) AND quantify the exact **Lovász-rounding / random-code / sphere-packing entropy barrier** preventing known constructions from approaching $\vartheta(C_7) = 3.3176672074$ as $n \to \infty$.

---

## Critique & Definitive 3-Cycle Synthesis (`@gate-critic`) — `cycle28/critic/cycle28_scoreboard.md`
- Independently verify BOTH probes (**strict `< 45s`**!) and ALL 4 inventor scripts (**strict `< 60s`**!) under `1T / 2 GiB prlimit / -B -u -W error`.
- Enforce strict `C5^{4,6}_{lin,nonlin}`, `Rule #1`, and `gate_harness.py` checks.
- Write `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/critic/cycle28_scoreboard.md` including a **Definitive 3-Cycle Option-1 Synthesis Verdict (Cycles 26–28 + Gen 1–24 + Cycles 1–25)** and tag `@coordinator [done]`.
