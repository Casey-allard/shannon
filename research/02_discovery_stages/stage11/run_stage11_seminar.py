#!/usr/bin/env python3
"""
Stage 11 First-Principles Interdisciplinary Discovery Lab Seminar (E1-E5 + Red-Team).
Runs Stage 1 (Opening Position Papers), Stage 2A (Red-Team Wall Audit & Fusion),
Stage 2B (Peer Cross-Examination & Mechanism Mutation), and Stage 2C (Final
Convergence Memo & Ranked Stage 3 Experiment Proposals) — purely blackboard theory
before touching code or GPU compute.
"""
import os

SEMINAR_DIR = "/home/callard/shannon/research/02_discovery_stages/stage11/seminar"
OUT_MEMO = "/home/callard/shannon/research/02_discovery_stages/stage11/STAGE11_CONVERGENCE_MEMO.md"
SCHEMA_STR = {"type": "string"}

os.makedirs(SEMINAR_DIR, exist_ok=True)

COMMON_CONSTITUTION = """
Standing Research Guardrails (MUST OBEY):
1. Anchor strictly on /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md
   and /home/callard/shannon/research/02_discovery_stages/stage10/MECHANISM_BLUEPRINT_AUDIT.md
   (plus relevant Stage 10 metadata JSONs in /home/callard/shannon/research/02_discovery_stages/stage10/metadata/
   and /home/callard/shannon/DEAD_ENDS_REGISTRY.md). Do NOT load THEORY_LEDGER.md or sprawling archives.
2. PURE BLACKBOARD THEORY ONLY (Stage 1-2):
   - Do NOT write any Python/C++/CUDA/Lean solver scripts, do NOT run GPU searches,
     and do NOT create or modify ANY file outside your single assigned markdown output path.
   - Read-only paths (NEVER modify): ShannonC7/, papers/paper/, papers/arxiv_paper_c7_lower/, /mnt/nvme2tb/,
     THEORY_LEDGER.md, research/02_discovery_stages/stage10/. Zero /tmp usage.
3. Think uncapped and rigorously from first principles across physics, harmonics, fluid/symplectic
   geometry, field theory, quasicrystals, nonlinear complexity, and algebraic coding.
   Wait-free self-correction: before endorsing your own mechanism, try hard to falsify it against
   C_5, C_7^c (W32.3 lock: Phi(C_7^c) in (2.109916264, sqrt(5)] if submultiplicative),
   C_7 ⊠ C_7^c = 7, continuous p^*, and Walls 1-22 (including Lean theorems in ShannonC7/*.lean).
4. Always write your full essay via write_file to your assigned path AND pass a crisp,
   self-contained mathematical summary (definitions, exact equations/claims, honest weaknesses,
   and cross-disciplinary hooks) into the `finish` tool.
"""


def build_standing_theorists():
    specs = [
        (
            "e1_statphys",
            "E1 Stat-Phys Contour Theorist",
            f"{SEMINAR_DIR}/pos1_e1.md",
            f"{SEMINAR_DIR}/pos2_e1.md",
            """You are E1 — Statistical Field Theory & Zero-Temperature Hard-Core Contour Theorist.
Focus Equivalency: **E1 (Pirogov-Sinai Contours / Lee-Yang Zero-Free Hard-Core Cluster Expansion)** targeting **Door UB-1**.
Primary Observed Anchors to read first:
- /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md
- /home/callard/shannon/research/02_discovery_stages/stage10/MECHANISM_BLUEPRINT_AUDIT.md
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m2_holonomy_and_blocking.json
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m3_ultrahigh_d_scaling.json

Key Walls to Escape: Wall 6 (Positive-Gram/Bernoulli), Wall 17-18 (`Var(P_1) <= 0.7659^d -> 0`, `T_c` SOS failure on `C_7^c`), Wall 20 (`H1-H4`, 2D-Plaquette quotient `= vartheta^4`), Wall 21 (`2D-rect` MP bulk match; `D_KL/d < eta_max` at `d >= 6` in M3).
Empirical Puzzle in M2/M3: Every witness `d=1..7` has `b_0(void) = 0`; 1-blocker boundary `b_1` drops `0.500 -> 0.00043..0.00091` across `d=1..5` then rebounds 10x to `0.00532` at `d=6` (`var_b`: `2.26 -> 8.34 -> 18.97`), while minimal separations jam globally in two competing scales `{+2: 58%, +3: 42%}` instead of C_5's single `+2` lattice.

Invent or refute a genuine Pirogov-Sinai / Mayer / Lee-Yang or transfer-contour mechanism that:
- Explicitly separates deterministic maximal zero-void (`b_0=0`) odd-7-cycle incompatibility from Bernoulli / Marchenko-Pastur typical sets past `d >= 6`;
- Translates the `{+2,+3}` Peierls domain-wall frustration into an additive free-energy bound `(1/d) log Z_d` or packing deficit `< ln(vartheta(C_7))` without truncating to local quotients (`H4`/2D-plaquette);
- States concrete `C_5 / C_7^c / C_7` kill-switches and honestly identifies where standard Kotecky-Preiss / Dobrushin uniqueness fails at high fugacity `lambda` or finite `d`.""" + "\n" + COMMON_CONSTITUTION,
        ),
        (
            "e2_gauge",
            "E2 Idempotence & Gauge Theorist",
            f"{SEMINAR_DIR}/pos1_e2.md",
            f"{SEMINAR_DIR}/pos2_e2.md",
            """You are E2 — Non-Perturbative Gauge Theory, Discrete Flux Quantization & Spectral Uncertainty Theorist.
Focus Equivalency: **E2 (Discrete `(sigma, S = B_d sigma)` Idempotence Uncertainty coupled to Non-Quotiented Global Odd-7-Cycle Holonomy)** targeting **Door UB-1**.
Primary Observed Anchors to read first:
- /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md
- /home/callard/shannon/research/02_discovery_stages/stage10/MECHANISM_BLUEPRINT_AUDIT.md
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m1_idempotence_scaling.json
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m2_holonomy_and_blocking.json
- /home/callard/shannon/research/02_discovery_stages/stage10/syntheses/redteam_ub1.md (first ~150 lines if needed)

Key Walls to Escape: Wall 7 (smooth `k`-loops killed by 7-mode 3-wave Muirhead Hessians, `|lam_3/th|^d ~ 3.494^d`), Wall 20 (slice/torus quotients), Wall 21 (continuous `p^*` achieves `99.98%` bispectral cancellation with `act_E = O(1)`).
Empirical Puzzle in M1: On `C_5` (`d=2,4`), exact-warm optimization hits zero defect (`~10^-14`). On `C_7` at `c = vartheta` (`d=4,5`), `witness_warm` idempotence defect jumps `0.15629 -> 0.18901`, with **98.7%-99.7% concentrated in `L_box = ||S^2 - S||^2`** (`box/M = 0.154 -> 0.188`), **24.3%-25.5% of `||S^2 - S||^2` forced into the forbidden `A`-cone**, while low-shell `Z`-cone energy `uZ_low_frac` collapses `1.0 -> 0.300 -> 0.0276 -> 0.00217` (`d=2..5`, vs `0.149` for `C_5` at `d=5`)!

Invent or refute a genuine exact Fourier-physical inequality / discrete Wilson-holonomy quantization theorem tying `sigma in {0,1}` and `S = B_d sigma in {0,1}` (where `S` counts active `2^d` closed/open unit-box transitions) across unquotiented `Z_7^d` odd cycles so that `p^*` smooth profiles are bypassed and `c = vartheta` incurs extensive `Omega(M)` or amortized frustration as `d -> infinity`. Identify any subtle trap where high-shell `Z`-cone cancellations allow `||S^2 - S||^2` to vanish on sparser non-periodic sets or sublinearly with `d`.""" + "\n" + COMMON_CONSTITUTION,
        ),
        (
            "e3_quasicrystal",
            "E3 Rauzy Quasicrystal Theorist",
            f"{SEMINAR_DIR}/pos1_e3.md",
            f"{SEMINAR_DIR}/pos2_e3.md",
            """You are E3 — Aperiodic Quasicrystals, Cut-and-Project Harmonic Geometry & Pisot Discrepancy Theorist.
Focus Equivalency: **E3 (Cubic Pisot `R_7` Rauzy Tile & `R^{2d}` Cut-and-Project Discrepancy / Multi-Scale Packing Defect)** bridging **Doors UB-1 & LB**.
Primary Observed Anchors to read first:
- /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md
- /home/callard/shannon/research/02_discovery_stages/stage10/MECHANISM_BLUEPRINT_AUDIT.md
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m2_holonomy_and_blocking.json
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m3_ultrahigh_d_scaling.json
- /home/callard/shannon/research/02_discovery_stages/stage10/syntheses/redteam_r1.md (relevant parts)

Key Walls to Escape: Wall 10 (single-lattice Parseval `||v_0||_2 ~ 2.111`), Wall 14 (Fubini `(3*vartheta/7)^d = 1.4219^d` / sinc^2 damping), Wall 20 (periodic quotients), plus Lean `continuous_torus7_exact_equivalence` (toral volume vs discrete `alpha` coincidence — prove why you are NOT just re-proving continuous torus packing!).
Empirical Puzzle in R1/M2/M3: On `C_5`, quadratic conjugate `r_1 = phi^-1` builds a 1D rank-1 lattice (`100% +2` separation) tiling `2*sqrt(5)/5 = 0.8944^d` seamlessly (`def=0` in `M1`). On `C_7`, cubic Galois `t^3 + 7t^2 - 49t + 49 = 0` produces `r_2 = 2.24698 > 1` (`r_2^{340} = 10^{119.5}`), `lam_3 = -11.5918`, two non-edge scales `{+-2, +-3}` locked globally at `58% : 42%`, AND `C_7`'s Lovasz covered volume `(2*vartheta/7)^d = 0.9479^d` strictly exceeds `C_5`'s `0.8944^d`! Wait: how can `0.9479` possibly beat `0.8944` locally without creating global Voronoi/Meyer-set tiling frustration in `R^{2d}`?

Invent or refute an exact quasicrystal / Meyer-set / Beurling-Gabor / multi-scale Fourier discrepancy mechanism in the cubic Galois embedding `Z[zeta_7 + zeta_7^-1] -> R^{2d}` showing why discrete `{0,1}` packings in `Z_7^d` cannot asymptotically match the `0.9479^d` box volume allowed by smooth Lovasz vectors (giving UB-1), OR how deliberate aperiodic Rauzy defects generate denser non-lattice `LB` codes past `3.25884`. Be ruthless about distinguishing continuous-torus equivalence (`alpha_open2(T_7^d) = alpha(C_7^d)`) from any naive Voronoi volume bound!""" + "\n" + COMMON_CONSTITUTION,
        ),
        (
            "e4_containers",
            "E4 Nonlinear Containers & UB-2 Theorist",
            f"{SEMINAR_DIR}/pos1_e4.md",
            f"{SEMINAR_DIR}/pos2_e4.md",
            """You are E4 — Extremal Combinatorics, Nonlinear Complexity (`VP != VNP` / Tensor Geometry) & Contextuality Monotones Theorist.
Focus Equivalency: **E4 (Nonlinear Hypergraph Containers, Bukh-Cox / Non-Linear Functional & `[GAP-UB2]` Dual Corner)** targeting **Door UB-2**.
Primary Observed Anchors to read first:
- /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md
- /home/callard/shannon/research/02_discovery_stages/stage10/MECHANISM_BLUEPRINT_AUDIT.md
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m4_dual_corner_geometry.json
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m5_w33_audit.json
- Check Lean theorems first: `grep -n "theorem " /home/callard/shannon/ShannonC7/*.lean` (especially `W32.3`: `no_functional_le_lovaszC7Compl_beats_c7`, `conic_family_collapse_c7_ge_lovasz`, `projRank_c7_ge_seven_halves`, `vrana_vt_simplex_collapse`).

Key Walls to Escape: Wall 1 (`conic -> vartheta`), Wall 2/15 (`minrk_F(C_7^d) >= 3.5^d` over ALL fields), Wall 19 (32 Stage 1 no-go invariant classes, `COP_0 = vartheta`, **ALL tight & non-tight clique `m`-tensor CVZ functionals collapse to `>= 3.5` on `C_7` and `>= 2.5` on `C_5` via Schur-Weyl + Bukh-Cox**, `Phi_OL / Phi_A` fail, `9/4` circular).
Empirical Anchors in M4/M5:
- All `{0,1}` antiblocker vertices of `C_5`, `C_7`, `C_7^c` lie strictly ON `partial TH(bar{G})`; ONLY uniform rays protrude (`1.11803` on `C_5`, `1.10589` on `C_7`, `1.05496` on `C_7^c`). Inside `C_7 ⊠ C_7^c` (`n=49`), Kronecker vertex ray `(1/3)1 ⊗ [0,1,0,0,1,0,1]` ALSO protrudes (`mu_TH = 1.105890`).
- `M5` showed `W(3,3)` separates `alpha=7 < vartheta=10` without linear rank beating `10` (`F_3`-rank `= 11`), proving contextuality separation need not live in Haemers rank — yet `C_7^d` requires an *asymptotic* separation obeying **`W32.3`**: `Phi(C_5) = sqrt(5) => Phi(C_7^c) in (2.109916264, sqrt(5)]` and `Phi(G ⊠ H) <= Phi(G)*Phi(H)`.

Construct and stress-test concrete candidate `[GAP-UB2]` dual functionals `Phi` (or hypergraph-container / subadditive Shannon entropy / non-conic variational norms — e.g. Strassen asymptotic spectrum / Vrana-style spectral-plus-entropic or Bukh-Cox nonlinear VC/entropy monotones — verifying you do NOT violate `vrana_vt_simplex_collapse`!). Immediately test EVERY candidate against the **`W32.3` guillotine** (`C_5`, `C_7^c`, `C_7`, `C_7 ⊠ C_7^c`) right on the blackboard! If a sub-family collapses back to `vartheta` or violates `⊠`-submultiplicativity / `W32.3`, refute it openly and search for what genuinely survives.""" + "\n" + COMMON_CONSTITUTION,
        ),
        (
            "e5_coding",
            "E5 Prime-d Coding & H_705 Catalysis Theorist",
            f"{SEMINAR_DIR}/pos1_e5.md",
            f"{SEMINAR_DIR}/pos2_e5.md",
            """You are E5 — Algebraic Coding Theory, Finite-Ring Arithmetic & Bit-Sliced Combinatorial Architecture Theorist.
Focus Equivalency: **E5 (Constructive Prime-`d >= 7` Non-Lattice Codes & Multi-Letter `H_705`+ Catalysis Beyond `3.2588400662`)** targeting **Door LB**.
Primary Observed Anchors to read first:
- /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md
- /home/callard/shannon/research/02_discovery_stages/stage10/MECHANISM_BLUEPRINT_AUDIT.md
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m2_holonomy_and_blocking.json
- /home/callard/shannon/research/02_discovery_stages/stage10/metadata/m3_ultrahigh_d_scaling.json
- /home/callard/shannon/ShannonC7/LayeredSubstLower.lean (lines 540-620), /home/callard/shannon/ShannonC7/S3bJ45Lower.lean (lines 800-840), and /home/callard/shannon/ShannonC7/Wave26Lower.lean (lines 1980-2040 — read-only!)

Key Walls to Escape: Wall 5 (1D/quotient/orbifold gadgets `< 3.258839`), Wall 10/13/14 (Korobov `7^5+1` has no `d=6..8` twin; `d=9..12` Mahler/LLL fail), Wall 12/16/17 (`H_705` fixed-port `134,753` saturated; `m=63` `ub=135,080`; `E0K3` `vartheta=367`), Wall 18/22 (non-`H_705` 5D `Rank1B = 3.257911`; `Cl(0,6)` `±3` GPU at `d=6,7 = 1,037/3,362` < certified `1,109/3,686`).
Empirical Discovery in M3 (`Iter S3b`): Iterating `S3b` (`d=340 -> 82,620`) **drops** the rate monotonically from Wave 26 (`3.258840066218354` at `d=340`) down to `3.258826789541799` as catalytic letters `N` (`9.422% -> 0%`) and `H,V` (`5.589% -> 0%`) decay away! Why did `W26`'s one-shot `R170_w26 -> C2_s3b` outer product gain `+0.00001328`? And in `M2`, the 4 inequivalent 5D `367`-crystals differ strictly in `XOR+POPCOUNT mod 256` classes (`120, 228, 44, 164`) while `d=6` (`1,109`) jumps `10x` in `b_1` boundary fragility (`0.00532`) and acquires `32` axial `(2,2,3)` triples!

Design genuinely new lower-bound architectures along BOTH sub-tracks:
1. **Multi-letter catalytic replacement (`d <= 15` inner cores or `C_k` outer combinators beyond `C2_s3b` / `S3b`)** deliberately maximizing `N,H,V,O` cross-port catalytic amplification instead of letting them decay under iterated `S3b`, AND/OR breaking out of `H_705`'s `S_1`-locked 5D equivalence class via algebraic 7D/11D/13D base realizations;
2. **Prime-dimension (`d in {7, 11, 13}`) non-lattice constructions** (twisted character sums / Goppa/Reed-Solomon mod-7 cosets / CRT nonlinear residue couplings / layered Hadamard-Sidon fibers) designed natively for RTX 4090 **bit-sliced balanced ternary `(pos_bits, neg_bits)` `XOR + POPCOUNT` mod `Z/256Z`** (`10-14 TOPS`, no dense matmul!).
Quantify exact size targets needed to beat `3.2588400662` (e.g. `alpha(C_7^7) >= 3,905`, `alpha(C_7^{11}) >= 445,812`, `alpha(C_7^{13}) >= 4,734,043`, or superior catalytic realization `(B,N,A,D,O,H,V)` weights!).""" + "\n" + COMMON_CONSTITUTION,
        ),
    ]

    handles = {}
    for key, role, p1, p2, sys_p in specs:
        handles[key] = {
            "handle": agent(prompt=sys_p, role=role, type_name="self", workspace="inherit", model="pro"),
            "role": role,
            "pos1_path": p1,
            "pos2_path": p2,
        }

    redteam_sys = (
        """You are the First-Principles Socratic Red-Team Synthesizer.
You are NOT a compliance auditor or formatting cop: you are the sharpest adversary and cross-disciplinary unifier on the faculty.
Primary Ground Truth:
- /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md
- /home/callard/shannon/research/02_discovery_stages/stage10/MECHANISM_BLUEPRINT_AUDIT.md
- /home/callard/shannon/DEAD_ENDS_REGISTRY.md
- Lean 4 theorem index (`grep "^theorem " /home/callard/shannon/ShannonC7/*.lean`) to ensure ZERO disguised rediscovery of closed theorems (`tensor_closed_copositive_collapse`, `no_functional_le_lovaszC7Compl_beats_c7`, `projRank_c7_ge_seven_halves`, `continuous_torus7_exact_equivalence`, `vrana_vt_simplex_collapse`, etc.).

Your mission in Stage 2A (`__SEMINAR_DIR__/redteam_round1.md`) and Stage 2C (`__OUT_MEMO__`):
1. Hunt aggressively for exact **1-line counterexamples** (`C_5`, `C_7^c` `W32.3`, `C_7 ⊠ C_7^c`, `p^*`, finite `d=1..5` values, Schur-Weyl collapse, periodic quotient leakage, or naive volume fallacy) to kill flawed proposals cheaply on the blackboard!
2. Spot **hidden structural isomorphisms** across E1-E5 (e.g., E1 `{+2/+3}` contour frustration == E2 `{0,1}` box-idempotence leakage into `A`-cone == E3 Rauzy `R_7` `R^{2d}` tiling discrepancy!).
3. Drive a demanding Round 2 cross-examination forcing peers to confront each other and fix flaws or concede cleanly.
4. Converge on a crisp, honest Final Convergence Memo separating (a) **Proved Blackboard Results**, (b) **Pruned Branches + Counterexamples**, and (c) **Ranked Surviving Stage 3 Experiment Proposals** with exact Direct-Hit Relevance Checks and falsifiable kill-switches — **STOPPING before any code or GPU run** so the user can review and greenlight Stage 3."""
        .replace("__SEMINAR_DIR__", SEMINAR_DIR)
        .replace("__OUT_MEMO__", OUT_MEMO)
        + "\n"
        + COMMON_CONSTITUTION
    )

    redteam = agent(
        prompt=redteam_sys,
        role="Socratic Red-Team Synthesizer",
        type_name="self",
        workspace="inherit",
        model="pro",
    )
    return specs, handles, redteam


async def main():
    specs, handles, redteam = build_standing_theorists()
    keys = [s[0] for s in specs]

    phase("Stage 1: Opening Position Papers (E1-E5)")
    log("Launching E1-E5 opening position papers in parallel (model=pro, uncapped theory)...")
    pos1_tasks = [
        {
            "key": k,
            "handle": handles[k]["handle"],
            "prompt": (
                f"STAGE 1 OPENING POSITION PAPER.\n"
                f"Read your required workspace files and `CORE_THEORY_MAP.md` / `MECHANISM_BLUEPRINT_AUDIT.md`.\n"
                f"Develop your first-principles mathematical proposal and adversarial self-critique for your assigned equivalency.\n"
                f"Write the complete dossier to `{handles[k]['pos1_path']}` using `write_file`, "
                f"then return a dense self-contained mathematical summary (core construction/theorem target, "
                f"how it escapes specific Walls, exact equations, honest failure modes, and proposed `C_5/C_7^c/C_7` kill-switch) to `finish`."
            ),
        }
        for k in keys
    ]
    pos1_summaries = await parallel(
        pos1_tasks,
        lambda item: item["handle"](item["prompt"], SCHEMA_STR),
    )
    pos1_map = dict(zip(keys, pos1_summaries))
    for k in keys:
        log(f"Stage 1 finished: {k} -> {handles[k]['pos1_path']} ({len(pos1_map[k])} chars summary)")

    phase("Stage 2A: Red-Team Wall Audit & Cross-Field Fusion")
    log("Running Red-Team Turn 1 across all 5 opening position papers...")
    rt1_prompt = (
        f"STAGE 2A RED-TEAM AUDIT, FUSION HUNT & ROUND 2 DIRECTIVES.\n"
        f"Read ALL five opening position papers:\n"
        + "\n".join(f"- {k}: `{handles[k]['pos1_path']}`" for k in keys)
        + f"\nAlso inspect `/home/callard/shannon/DEAD_ENDS_REGISTRY.md` and run a quick `grep '^theorem '` on `/home/callard/shannon/ShannonC7/*.lean` "
        f"to ensure none of E1-E5 secretly reproduces a closed Wall (1-22) or Lean no-go theorem.\n\n"
        f"Round 1 Summaries from E1-E5:\n"
        + "\n\n".join(f"### {k}\n{pos1_map[k]}" for k in keys)
        + f"\n\nWrite `{SEMINAR_DIR}/redteam_round1.md` containing:\n"
        f"1. **Blackboard Counterexample Audit** (which exact sub-mechanisms fail on `C_5`, `C_7^c` `W32.3`, `C_7 ⊠ C_7^c`, `p^*`, Wall 15/19/20/21, or `continuous_torus7_exact_equivalence`, with 1-line counterexamples).\n"
        f"2. **Hidden Cross-Disciplinary Isomorphisms** connecting `E1..E5` (especially any bridge linking E1+E2+E3 on `UB-1`, or `M4`/`M5` insights feeding `E4`/`E5`).\n"
        f"3. **Hard Round 2 Cross-Examination Mandates** addressed directly to EACH of `E1, E2, E3, E4, E5` telling them which peer proposals they MUST attack/fuse with, what fatal objection they must answer or concede, and what exact diagnostic test would settle them.\n"
        f"Return a concise actionable digest for Round 2 to `finish`."
    )
    rt1_summary = await redteam(rt1_prompt, SCHEMA_STR)
    log(f"Stage 2A finished -> {SEMINAR_DIR}/redteam_round1.md")

    phase("Stage 2B: Round 2 Peer Cross-Examination & Mutation")
    log("Running Round 2 peer debate across E1-E5 in parallel...")
    all_pos1_paths = "\n".join(f"- {k}: `{handles[k]['pos1_path']}`" for k in keys)
    pos2_tasks = [
        {
            "key": k,
            "handle": handles[k]["handle"],
            "prompt": (
                f"STAGE 2B ROUND 2 PEER CROSS-EXAMINATION & MUTATION.\n"
                f"Read the Red-Team audit `{SEMINAR_DIR}/redteam_round1.md` AND all peer Stage 1 papers relevant to your cross-links:\n"
                f"{all_pos1_paths}\n\n"
                f"Red-Team Digest:\n{rt1_summary}\n\n"
                f"Directly engage Red-Team's objections and your peers:\n"
                f"1. **Concede cleanly** any part of your Round 1 idea that fell to a counterexample or Wall—do NOT defend dead mechanisms.\n"
                f"2. **Cross-Examine & Fuse:** Critique peers (`E1-E5`) and fuse strongest surviving structures (e.g., if E1+E2+E3 unify into a single tighter mechanism, build that shared object explicitly).\n"
                f"3. **Direct-Hit Relevance Gate & Stage 3 Spec:** For whatever survives (zero or 1-2 crisp mechanisms/constructions max), write down the exact Direct-Hit Gate (Target link, Wall escape, C5/W32.3 sharpness, and numerical/formal falsifiability kill-switch). Remember: STILL NO SOLVER/GPU CODE WRITTEN.\n"
                f"Save your Round 2 response to `{handles[k]['pos2_path']}` via `write_file`, and return your crisp final verdict/mutations to `finish`."
            ),
        }
        for k in keys
    ]
    pos2_summaries = await parallel(
        pos2_tasks,
        lambda item: item["handle"](item["prompt"], SCHEMA_STR),
    )
    pos2_map = dict(zip(keys, pos2_summaries))
    for k in keys:
        log(f"Stage 2B finished: {k} -> {handles[k]['pos2_path']} ({len(pos2_map[k])} chars summary)")

    phase("Stage 2C: Final Convergence Memo & Stage 3 Experiment Proposals")
    log("Synthesizing Final Convergence Memo & Stage 3 Gate Proposals...")
    rt2_prompt = (
        f"STAGE 2C FINAL CONVERGENCE MEMO (STOP BEFORE CODE FOR USER GREENLIGHT).\n"
        f"Read all five Round 2 dossiers:\n"
        + "\n".join(f"- {k}: `{handles[k]['pos2_path']}`" for k in keys)
        + f"\n\nRound 2 Summaries:\n"
        + "\n\n".join(f"### {k}\n{pos2_map[k]}" for k in keys)
        + f"\n\nWrite the authoritative `/home/callard/shannon/research/02_discovery_stages/stage11/STAGE11_CONVERGENCE_MEMO.md` using `write_file`, strictly organized into:\n"
        f"1. **Executive Verdict & Cross-Disciplinary Unification** (what survived from `E1-E5`, including any E1+E2+E3 or E4/E5 fusions, and honest assessment of breakthrough plausibility).\n"
        f"2. **Proved Blackboard Lemmas & Structural Equivalencies** (statements actually derived/verified during Stage 11).\n"
        f"3. **Pruned Branches & Exact 1-Line Counterexamples** (candidates killed in Stage 11 so we never re-run them).\n"
        f"4. **Ranked Surviving Stage 3 Experiment Proposals (Ready for User Approval Only — DO NOT RUN)** passing all 4 Direct-Hit Relevance Gate checks:\n"
        f"   - Exact target (`UB-1`, `UB-2`/`W32.3`, or `LB > 3.258840066218353`),\n"
        f"   - Explicit Wall 1-22 escape mechanism,\n"
        f"   - Diagnostic anchor test (`C_5`, `C_7^c`, `d=4..5`, or `p^*`),\n"
        f"   - Explicit numerical kill-switch (`Prune immediately if ...`), and where discrete search applies, bit-sliced ternary `XOR + POPCOUNT mod Z/256Z` on RTX 4090 / CPU.\n"
        f"5. **Recommended Next Living-Brain Updates** (`CORE_THEORY_MAP.md` / `DEAD_ENDS_REGISTRY.md` delta).\n"
        f"Return a complete, high-signal executive summary of the Convergence Memo to `finish`."
    )
    final_summary = await redteam(rt2_prompt, SCHEMA_STR)
    log(f"Stage 2C finished -> {OUT_MEMO} ({len(final_summary)} chars summary)")
    print(f"STAGE11_SEMINAR_COMPLETE\nMEMO={OUT_MEMO}\n\n{final_summary}")


await main()
