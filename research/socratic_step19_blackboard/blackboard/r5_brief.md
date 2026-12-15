# Round 5 brief — multi-zone codes vs. the zone-uniform ceiling

Coordinator: lead session. Three seats work at the same time and talk through ONE shared file.

## Goal (unchanged)
Beat C23 on the letter route: a verified code giving rate > **367.549380** per letter on H₆ (pentagon B-A-V-H-D + pendant N at B; weights B=359, A=19, V=8, H=8, D=26, N=322) or on P* = C₅[359,19,8,8,348] (cycle order B,A,V,H,D). Any H₆ or P* rate r gives Θ(C₇) ≥ r^{1/5}; C23 = 3.2588407547 needs r > 367.549380.
Or: prove that a named construction family can never reach it (a ceiling), and say exactly which hidden assumption the next family must drop.

## Where we are (all verified, zero-shared-code)
- ϑ_w(P*) = 367.58856. The target needs 93.3% of P*'s ϑ-excess above 367.
- **P\* record 367.324453**: 2-zone pattern code, zones 8+8, ≤ 3 light labels per zone, 87,440 words (`r4_corner/code2z_w359_19_8_8_348_m16_L3.txt`). 55.1% of the excess.
- **H₆ record 367.4156** (Track P): 1-zone "marked skeleton" family, m = 12 block (`track_p/skel_T4_m12.json`, 6,327 words, rate 367.41475) and products. Skeletons: words g0* l1 g1* … lt gt*, light letters A/V/H/D, gap marks B or N; one skeleton set is a code for every m. Read `blackboard/track_p_round2_digest.md`.
- Round 4 (`blackboard/r4_corner.md`, read §2, §4, §5, §6): k-zone pattern codes = weighted independent sets of G^{⊠k}, where G is the **pattern graph** of one zone (vertices = self-feasible patterns, weight = exact integer weight of all realisations; P ~ Q iff some interleaving of realisations is confusable). On P_K the 2-zone codes beat every 1-zone code; on P* the 2-zone step moved 367.180 → 367.324.
- Every rung adds less (P_K corner constants 1 → 1.0715 → 1.1034 → 1.1128; ϑ = 1.1716). Not decisive.
- Upper side: no bound below ϑ is known on any weighted pentagon. HTS / fractional Haemers / every known spectral point is ≥ ϑ on C₅[q] (Prop H, Thm D1).

## Seats

### Seat C — Constructor (`r5_constructor/`, report `blackboard/r5_constructor.md`)
Priority order:
1. **2-zone marked skeletons on H₆** (the cross-pollination of Track P and round 4). Build the skeleton graph of one zone (vertices = self-feasible marked skeletons of a zone of length m_z, exact integer weights including the pendant N), take G², solve weighted MIS (CP-SAT, warm-started from the product of Track P's 1-zone optimum with itself), m_z = 6, 8, 10, 12. Every 2-zone code beats the 1-zone code of the same total length or ties it; the question is by how much.
2. **3-zone codes** on P* and on H₆: restrict G^{⊠3} to the top vertices of G² (by weight) times G, plus everything in the 2-zone optimum; also unequal zone lengths.
3. Warm-started longer 2-zone runs on P* (levels ≤ 3, m = 14–20).
Use the ceiling seat's numbers to choose zone lengths: do not spend hours where the ceiling is already below the target.
Every claimed code is exported as an explicit word file and checked by a separate verifier you write (no shared code with the builder): exact integer weight, 0 confusable pairs.

### Seat U — Ceiling prover (`r5_ceiling/`, report `blackboard/r5_ceiling.md`)
1. **Zone-uniform ceiling.** For the P* pattern graph G_{m_z} and the H₆ skeleton graph S_{m_z} of a zone of length m_z, compute ϑ_w(G_{m_z})^{1/m_z}. Because k-zone codes are independent sets of G^{⊠k}, and ϑ is multiplicative and ≥ Θ, this caps every k-zone pattern code with zone length m_z, **for every k**. Do m_z = 1, 2, …, as far as feasible (at least through 12).
   - All levels must be covered: compute ϑ on levels ≤ L exactly and bound the rest rigorously (ϑ(G) ≤ ϑ(G[S]) + ϑ(G[V∖S]) and ϑ ≤ total weight), or show higher levels are dominated.
   - Certify each value: dual matrix with λ_max check in exact/interval arithmetic, two solvers (CLARABEL + SCS/MOSEK-free alternative), primal repair for the lower side. Report the curve m_z ↦ ceiling with error bars.
   - Answer: **for which zone lengths is the ceiling above 367.549380?** If it falls below for all m_z ≥ m₀, then k-zone pattern/skeleton codes with zones ≥ m₀ are permanently closed — state it as a theorem with the certificate files.
2. Same curve for P_K in the Poisson limit, (1/T)·log ϑ_w(G(T)) with all levels, T ∈ {0.25, 0.5, 0.75, 1}: does it tend to 4 − 2√2 as T → 0?
3. Mixed-length zones: show the ceiling for zones of lengths (m₁, …, m_k) is ∏ ϑ(G_{m_i}), so the per-letter cap is the max over the lengths used.
4. Stretch: anything that bounds codes that are NOT pattern-closed below ϑ. Say clearly when a bound only covers a family.

### Seat T — Mechanism theorist / red team (`r5_theory/`, report `blackboard/r5_theory.md`)
Read the whole Step 19 synthesis (`STEP19_BLACKBOARD_SYNTHESIS.md`), round-3/4 boards, and query the archive (`scripts/archive_search.py`) for earlier mechanisms (Stages 1–41, Socratic 12–18, c7_new_math, upper_attack_v6) whose hidden assumption is exactly what round 5 drops.
1. Watch the shared board. When C and U disagree or one seat's result changes the other's plan, say so on the board within the hour.
2. **The next family.** Pattern-closed zones fix the heavy letter on each whole gap. General codes may switch heavy letters inside gaps ("domain walls") and need not contain every support. Formalise the smallest family strictly larger than k-zone pattern codes that is still finite-checkable (e.g. patterns with heavy walls at zone-relative positions, support-restricted families, hierarchical zones = zones of zones). Give its graph, its ceiling, and one small verified code that beats the same-length pattern optimum.
3. Red-team every claim on the board: wrong weights, missing interleavings, ceilings that silently drop levels.

## Shared blackboard protocol
- File: `blackboard/r5_shared.md`. Append-only. Each entry starts `### [C|U|T] <short title>` and has: claim, status tag ([PROVED]/[VERIFIED]/[NUMERICAL]/[CONJECTURE]/[REFUTED]), file paths, and "for C/U/T:" lines when it should change another seat's plan.
- Read the shared file at every milestone and at least every ~30 minutes of work. Answer questions addressed to you.
- Use `flock blackboard/r5_shared.md -c 'cat >> blackboard/r5_shared.md'` (or equivalent) to append safely.

## Rules (CLAUDE.md / AGENTS.md, non-negotiable)
- Python: `cd /home/callard/shannon/research/socratic_step19_blackboard && PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch CUDA_VISIBLE_DEVICES="" /home/callard/shannon/.venv/bin/python -B -W error <script>`.
- CPU budget: C ≤ 14 workers, U ≤ 8, T ≤ 4. Track M jobs (pids 3241554/5) are running; do not touch them.
- Prior-art check with `archive_search.py` before each new mechanism; hits are diagnostic, not bans.
- Zero-shared-code verification for every code and every certificate. Exact integers for weights. Never trust one solver residual.
- No arbitrary caps, no quit talk. Long jobs go in the background with logs; keep working while they run.
- Read-only: `ShannonC7/`, `paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, closed `research/stage1..41/`, `research/socratic_step12..18/`. Write only in your own directory, your report, and the shared board.
- Leave `research/stage26_theta_c7/scratch/` empty and build no binaries you leave behind. Do NOT commit; the lead verifies and commits.
- Report status honestly: FEASIBLE ≠ OPTIMAL, NUMERICAL ≠ PROVED.
