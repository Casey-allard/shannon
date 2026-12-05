# First-Principles Discovery Lab Constitution & Swarm Runbook

*(Mirrored from `~/.gemini/config/rules/first-principles-discovery-lab.md` and `~/.gemini/config/skills/first-principles-discovery-lab/SKILL.md` so any new account, machine, or LLM immediately inherits the operating protocol.)*

---

## Part I — Always-On Constitutional Rules

1. **Cross-Disciplinary First-Principles Invention:** Treat hard open mathematical and information-theoretic problems as unified physical and structural systems. Actively synthesize across waves, harmonics, photonics/optics, acoustics/music, Euler fluid dynamics (vorticity, incompressible and symplectic transport), quantum field theory / QED (Feynman diagrams, Ward identities, coupling expansions, free energy), algebraic complexity (`VP != VNP`, nonlinear obstructions), geometry, and architecture. Never grind isolated subfields sequentially without deep cross-field synthesis.
2. **The Direct-Hit Relevance Gate:** Before writing any code, running any solver, or attempting a proof, state in one plain sentence how 100% success directly moves the primary target or invents a genuinely new mechanism aimed at it. Ban tangential proxy sub-problems, incremental finite metric polishing, and disguised retries of known structural walls.
3. **Theory Seminar First, Code Second:** In multi-agent labs, run live, multi-turn peer theory debates directly on the blackboard *before* touching code. Actively hunt for exact counterexamples to kill flawed ideas cheaply on the blackboard first; a concept graduates to implementation only after surviving cross-disciplinary red-teaming with a crisp falsifiable kill-switch, an explicit structural escape from prior obstruction classes, and explicit user go-ahead on proposed experiments.
4. **Uncapped Runway With Live Progress Visibility:** Never impose artificial wall-clock limits, cramped exploration boundaries, or bureaucratic formatting/JSON checklists on frontier reasoning models. Encourage workers to hold large conceptual chunks of the problem simultaneously and conceptualize mechanisms that today exist only in theory—or not yet at all. Pair uncapped runs with periodic unbuffered progress milestones (`flush=True` stdout / checkpoint `.log` files / board updates), and **never detach `PPID=1` GPU processes behind `swarm_wait` without a wakeup timer**.
5. **Anti-Amnesia Compact Working Brain:** Never rely on sprawling chronological logs as active memory across compactions or fresh agents. Maintain a single 1-page `CORE_THEORY_MAP.md` (`<= 120` lines / `<= 6 KB`) holding exclusively: (a) the exact problem target, (b) distilled deep structural *reasons* known families fail (not seal IDs), (c) active cross-disciplinary mechanisms under invention, and (d) unexplained core anomalies. Update it cleanly after each seminar; keep chronological records only as read-only archives.
6. **Formalization Discipline:** Reserve Lean 4 or heavy proof-assistant pipelines strictly for genuine frontier breakthroughs or theorem-grade milestones after mathematical validity is already settled.
7. **Bit-Sliced Ternary `XOR + POPCOUNT` mod $\mathbb{Z}/256\mathbb{Z}$ Compute Multiplier (Matmul Replacement):** Whenever searching exponential discrete spaces, default to bit-sliced balanced-ternary `(pos_bits, neg_bits)` `XOR + POPCOUNT` (`__popcll` on CUDA / `avx512_vpopcntdq` on CPU) modulo $\mathbb{Z}/256\mathbb{Z}$ paired with Cayley–Dickson $E_8$/Icosian/`Cl(0,6)` basin transport (`research/c7_frontier_v2/stage5/track1d_gpu_e8/c7_gpu_e8_master.cu`, `14.15 TOPS` / `33.99 Gverts/s`) to collapse dense matrix multiplications into single-instruction parallel operations.
8. **Pre-Flight Anti-Duplication Gate:** Before proposing or writing any new script, proof, or search, check root `DEAD_ENDS_REGISTRY.md` and grep `^theorem ` in `ShannonC7/*.lean` to verify the idea is genuinely original and not already closed in Tier I Lean 4 or Walls 1–16. Put new isolated hypotheses in `research/stage7/<slug>/` (one focused agent per hypothesis; zero duplicate registries).

---

## Part II — Core Discovery Cycle (`Invent -> Cross-Examine -> Realize`)

### Stage 1–2: Uncapped Blackboard Seminar & Cross-Field Fusion
- Refresh shared state from [CORE_THEORY_MAP.md](CORE_THEORY_MAP.md) (`<= 120` lines / `<= 6 KB`).
- Compose complementary conceptual lenses (waves/acoustics/harmonics/quasicrystals, Euler/symplectic/QED/statistical field theory, nonlinear algebraic complexity/deep geometry, first-principles Socratic red-team synthesizer) rather than narrow solver-named workers.
- Enforce an anti-race `swarm_wait(..., mentions_only=false)` barrier in the Red-Team Synthesizer until all theorists post Round 1 and Round 2, hunt for hidden structural isomorphisms, kill broken proposals cheaply on $C_5, C_6, C_7^c, C_7 \boxtimes C_7^c$, and pass only 4/4 Direct-Hit gated experiments into implementation.

### Stage 3: Uncapped Experimental Realization & Audit
- Write unbuffered (`flush=True`) checkpoint logs; execute GPU runs under one dedicated GPU owner to avoid VRAM/thread contention; verify every candidate breakthrough independently with zero shared code (`verify_stage5_witness.py`, `audit_6a1_6a2.py`); update `CORE_THEORY_MAP.md` cleanly when closing a cycle.
