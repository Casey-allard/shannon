export const meta = {
  name: 'lens-x-blackboard',
  description: 'Cross-pollination round: five seats pair the SPC blackboard roles with the complex/time/geometry lens; three zero-shared-code verifiers; integration memo',
  phases: [
    { title: 'Seats', detail: 'hunter_time, theory_complex, spectral_riemann, windows, basecases_corner' },
    { title: 'Verify', detail: 'three independent verifiers over seat pairs' },
    { title: 'Integrate', detail: 'campaign README from verified claims' },
  ],
}

const CAMP = 'research/08_open_exploration/2026-12-18_lens-x-blackboard'
const BB = 'research/08_open_exploration/2026-12-18_spc-proof-blackboard'
const LENS = 'research/08_open_exploration/2026-12-18_complex-riemannian-lens'

const CONTEXT = `Repository: /home/callard/shannon (Shannon capacity of C7). Follow CLAUDE.md and AGENTS.md.
NEVER WORK IN A SILO (user rule): before and during your work, search the repo (scripts/archive_search.py with several phrasings and primitives; the archive index was rebuilt today and includes both parent campaigns) for prior work that helps or sparks ideas; cross-pollinate and state the connections; never restart a line already shown unable to decide Theta(C7).
Hygiene: run Python as: PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch CUDA_VISIBLE_DEVICES= /home/callard/shannon/.venv/bin/python -B -W error <script.py>. CPU only. Write ONLY inside ${CAMP}/ (your seat file seats/<seat>.md and your scripts/outputs under checks/<seat>/; verifiers under verify/). Never edit any other file (the parent campaigns are read-only for you). Do not commit or push. Leave scratch/ empty and no compiled binaries. Do not read giant archives wholesale. Keep data files under about 1 MB each (gzip larger ones).

Ground truth: 3.2588407547461085 < Theta(C7) <= theta(C7) = 7cos(pi/7)/(1+cos(pi/7)) ~ 3.3176672073940954. Both Theta<theta and Theta=theta are open.

Frame: A = adjacency of C7; W_s = I + sA; W = W_s^{tensor n}; m_n(s) = min over the simplex of p^T W p; F_n = m_n^(-1/n); F_inf = sup_n F_n, non-increasing, F_inf(u1) = theta, F_inf(1) = Theta (u1 = 1/(2cos(pi/7)) ~ 0.554958). The F6 route: C1 >= 0 at global minimisers for all n (now to be stated on (u1, 0.6], since the endpoint u1 fails), plus SP and G2, would give Theta < theta. KKT/C1/K_T conventions: research/08_open_exploration/2026-12-18_golden-convergents/checks/golden_n3.py and the blackboard's notation.

THIS ROUND crosses two campaigns finished today. Read both READMEs first, then the seat files and verdicts you need:
(1) SPC blackboard: ${BB}/README.md, seats/{marginals,spectral,basecases,hunter,theory}.md, verify/VERDICTS.md, code in checks/<seat>/ and verify/. SPC: every strict local KKT minimiser p of m_3(s) with m(p) <= T(s) = m1(s)*m2(s) has C1(p) > 0; at 3/5, T = 4436224/154985611. Verified highlights: SPC at 3/5 survives with a small margin (exact below-line record S57: m - T = -6.316e-5, C1 = +0.0696808, Theta-term < 0; S59 C1 = 0.0774; S63 C1 = 0.206); the C1 < 0 witness S62 (62 states) lies 1.13e-4 ABOVE T; C1 < 0 is driven by q-mass on pairs adjacent in all three coordinates, q(111) (0.0699 at S62 vs 0.0101 at p*); C1 = R - D_o with R = 2<u,(2I - K)u>_p >= 2V_h and D_o = Var_q(a) - E_q(a) (theory-1); real zeros of z -> p^T(I+zA)^{tensor n}p imply C1 > 0, p* has complex zeros (theory-2); C1 = Theta + 2Gamma with x, y (spectral seat); the plane L = {z = 2x+3y mod 7} is strict on (u1, u1^{1/3}) with C1 < 0 just above T and is a global minimiser at u1 with C1 = -0.944 (basecases-4..6); SPC fails above 1/sqrt2 against the best-known product line (hunter-1: a 33-code plus one state at distance 3, m = (1+w)/(34+32w), w = s^3); K_T > 0 iff W_SS > 0 and run thresholds (hunter-6); every proposed SPC proof route ruled out except the coupled inequality D_o < R with two closing separators (y; q(111) < 0.06).
(2) Lens: ${LENS}/README.md, seats/{temporal,geometry,complex,prior_art}.md, verify/*_verdicts.md, checks/. Verified highlights: along a run of k symbols W restricts to T_k = I + sA(P_k); for s > 1/2 the transfer step is a rotation by theta, cos(theta) = 1/(2s) (elliptic rotation of the hyperbolic upper half-plane about s e^{i theta}); T_k > 0 iff (k+1)theta < pi (ladder sigma_k = 1/(2cos(pi/(k+1))): u1, 1/sqrt3, 1/phi, 1/sqrt2, 1); 1/phi is invisible in the spectrum of W_s^{tensor n} for every n and appears only in open windows; pin theorem: only windows with zero-sum null vectors (even k) can pin a branch, so axis pins are u1, 1/phi, 1 (Lovasz points of C7, C5, C3); 2D windows mixing rook (s) and face-diagonal (s^2) steps add pins alpha = 0.660992531890 (chain (s,s^2,s,s^2,s), det g(s)g(-s), g = 1-s-s^2+s^3-s^4) and 1/sqrt2 (chain (s,s^2,s), det 1-2s^2); p*'s n=3 branch restructures 87 -> 57 -> 51 -> 45 at 1/phi, alpha, 1/sqrt2 (six-fold pins, exact); the F6 window (u1, 0.6] is pin-free on the recorded branches; 648 2D shapes give 89 thresholds below 1 (checks/temporal_shapes2d.json); Fisher-Rao Hessian at a KKT point = 2m*K_T (+) diag(slacks), C1 = first Neumann term of its inverse, Phi - C1 = D_res = 2<u, K_T^{-1}(I-K_T)^2 u>_p >= 0; branch events for n <= 3 are real-axis events (no complex pinching); det W_SS is a polymer-gas partition function (CX-12); F_inf has a proved corner at u1; the golden-convergents 63-state point at 34/55 is a saddle, the minimiser there (S57g) has C1 = 0.284; p*'s branch is undercut above 0.738 by the 34-state family with C1 < 0 up to 0.8017 (INT-1).
The user's framing: the complex plane, Euclidean versus Riemannian geometry, and a 'temporal dimension' that pins 1/phi; and they asked the blackboard team to cross-pollinate with the lens.
Claim statuses: proved (complete proof written in your seat file), computer-assisted (exact arithmetic), numerical, speculation. Certify every claimed strict local minimiser exactly (rational KKT, all weights > 0, all outside slacks > 0, W_SS positive definite by integer Bareiss or exact LDL) before it counts as a record. Label coincidences. Verify any literature citation you rely on, and never include user or project details in external queries.
Your final reply is data for the orchestrator: return the structured summary, listing every claim you want verified with an id, a precise statement, its status and its evidence path.`

const SEAT_SCHEMA = {
  type: 'object',
  properties: {
    file: { type: 'string' },
    headline: { type: 'string' },
    claims: {
      type: 'array',
      items: {
        type: 'object',
        properties: {
          id: { type: 'string' },
          statement: { type: 'string' },
          status: { type: 'string', enum: ['proved', 'computer-assisted', 'numerical', 'speculation'] },
          evidence: { type: 'string' },
        },
        required: ['id', 'statement', 'status', 'evidence'],
      },
    },
    surprises: { type: 'array', items: { type: 'string' } },
    open_questions: { type: 'array', items: { type: 'string' } },
  },
  required: ['file', 'headline', 'claims'],
}

const VERDICT_SCHEMA = {
  type: 'object',
  properties: {
    file: { type: 'string' },
    verdicts: {
      type: 'array',
      items: {
        type: 'object',
        properties: {
          id: { type: 'string' },
          verdict: { type: 'string', enum: ['confirmed', 'refuted', 'partially', 'unverified'] },
          reason: { type: 'string' },
          check: { type: 'string' },
        },
        required: ['id', 'verdict', 'reason'],
      },
    },
  },
  required: ['file', 'verdicts'],
}

const SEATS = [
  {
    key: 'hunter_time',
    prompt: `SEAT: HUNTER x TIME (window-aware hunt for SPC inside the F6 window). Write ${CAMP}/seats/hunter_time.md and code in ${CAMP}/checks/hunter_time/.
1. Search for strict local minimisers with m <= T(s) and C1 <= 0 at s in {0.56, 0.57, 0.58, 0.59, 3/5}, using the lens's run/window rules (TMP-7), pin theorem (G-9) and 2D thresholds (${LENS}/checks/temporal_shapes2d.json) to prune and to seed. Seeds to include: perturbations and repairs of the plane L (diagonal full fibres, strict on (u1, u1^{1/3})) and mixed-J planes; codes with distance-2 pairs (blackboard hunter-5: c_2 < 0 for s < 1/sqrt3); pinwheel-rich supports; descents that start above the line and cross it (blackboard marginals-8, which found S59); Lagrangian seeds (blackboard theory-8, which found S57). Reuse or adapt the blackboard's tools (${BB}/checks/hunter/hlib.py, hunt.py; checks/theory/lagrangian_seed_hunt.py; checks/marginals/descend_from.py) and say which. Report, per s, the lowest exactly certified below-line C1 and any C1 <= 0 below-line point (that would break SPC inside the window: certify it exactly with two independent methods).
2. Continue SPC's S57 branch (${BB}/checks/theory/S57_branch_track.json, track_branch.py) exactly past s = 0.6225 and across 1/phi: identify which window or pin governs its C1 descent (0.0697 at 3/5, 0.0357 at 0.615, 0.0155 at 0.62, 0.0116 at 0.6225) and its shedding 57 -> 54 -> 51; decide exactly whether its C1 reaches 0 while still below T (outside the F6 window, but it tests the mechanism).
3. Is (u1, 0.6] pin-free in general? List the 2D/3D shapes from the lens's dictionary with thresholds in (u1, 0.6] and zero-sum null vectors; check whether any recorded or newly found strict minimiser in the window contains one, and what happens to it there.`,
  },
  {
    key: 'theory_complex',
    prompt: `SEAT: THEORY x COMPLEX (does the complex plane decide the sign of C1?). Write ${CAMP}/seats/theory_complex.md and code in ${CAMP}/checks/theory_complex/.
1. Prove or refute: let G_p(t) = p^T (I + t s A)^{tensor n} p / m, the probability generating function of the conflict count a under q (q(a = k) = coefficient of t^k). If t_1..t_n are its roots (with multiplicity), then D_o = Var_q(a) - E_q(a) = - sum_j (1 - t_j)^(-2), hence C1 = R + sum_j (1 - t_j)^(-2) with R as in blackboard theory-1. Real roots reproduce blackboard theory-2 (Poisson-binomial: (1 - t_j)^(-2) = pi_j^2). A negative contribution needs a complex conjugate pair with |arg(1 - t)| in (pi/4, 3pi/4). Verify the identity exactly at the named points (p*, B, BLK, S57, S59, S63, S62, S65, the plane L, the 34-state family at s = 3/4, S57g at 34/55; supports in ${BB}/checks/marginals/exact_marginals.json, ${BB}/checks/theory/*.json and ${LENS}/checks/*.json) and tabulate the roots t_j in the complex plane with C1, R, q(111), y.
2. Find the cleanest root-location statement that separates the known C1 < 0 points from the below-line strict minimisers (for example the angle or the real part of (1 - t)^(-2) for the complex pair, or a region for t), and test it on the blackboard pools (${BB}/checks/marginals/pool_s0600.json.gz and pool_s0615.json.gz; see analyze.py for their format). Does it separate better than q(111) < 0.06 and y? Report exact gaps.
3. Connect to the lens's complex seat (branch functions, polymer-gas determinant CX-12, Galois structure) and look for a proof route of the form 'KKT + m <= T forces the complex pair into the safe sector', using G_p(1) = 1, G_p'(1) = E and d log m / ds = E/s along KKT branches (blackboard basecases-7). Say plainly where it fails, with an exact example if it does.`,
  },
  {
    key: 'spectral_riemann',
    prompt: `SEAT: SPECTRAL x RIEMANN (Fisher-Rao meets the spectral split of C1). Write ${CAMP}/seats/spectral_riemann.md and code in ${CAMP}/checks/spectral_riemann/.
1. C1 at a pin (lens next step 4): as s approaches a pin s* along a branch, K_T eigenvalues go to 0 along the dying window modes. Using C1 = Phi - D_res with D_res = 2<u, K_T^{-1}(I - K_T)^2 u>_p (lens G-21) and the blackboard's C1 = Theta + 2Gamma (x, y), derive the limits of C1, Phi, D_res, x and y at a pin from the degenerate block alone, and check them against the recorded drops on p*'s branch (0.345 -> 0.284 at 1/phi, 0.295 -> 0.239 at alpha, 0.250 -> 0.149 at 1/sqrt2; exact data in ${LENS}/checks/temporal_junctions_exact.json and temporal_kinks_n3.json). Is u orthogonal to the dying modes at the pin, or do Phi and D_res both blow up?
2. At S62, S65 (C1 < 0, above T), S57, S59, S63 (below T), p*, B: decompose C1, Phi and D_res in the K_T eigenbasis (the Fisher-Rao principal directions). Is negativity carried by low-curvature (near-pin) directions or by high ones? Does any spectral-geometric quantity (weight of u on the lowest K_T modes, distance to the nearest pin of the support's windows, the Fisher-Rao index of nearby saddles) separate the C1 < 0 points from the below-line set better than y? Test on the blackboard pools (${BB}/checks/marginals/pool_s0600.json.gz, pool_s0615.json.gz).
3. Is there a monotonicity in s (e.g. dC1/ds written through the Fisher-Rao Hessian, using (log m)'' = E - Phi) that, combined with the pin-free F6 window, could control C1 on (u1, 0.6]? Say plainly if not, with the obstruction.`,
  },
  {
    key: 'windows',
    prompt: `SEAT: WINDOWS (the window dictionary and the aligned-conflict mechanism). Write ${CAMP}/seats/windows.md and code in ${CAMP}/checks/windows/.
1. Build the window dictionary (lens next step 5): classify connected chains and cycles of states in Z7^3 using rook steps (coupling s), face-diagonal steps (s^2) and space-diagonal steps (s^3), up to the symmetry group of C7^3, at least up to 6 cells, whose Gram determinant factors into path or cycle determinants in a rescaled variable ('disguised windows': (s, s^2, s) with det 1 - 2s^2; the alternating 8-cycle of lens INT-3; the space-diagonal lines of lens INT-2 with coupling s^3). Give each one's positive-definiteness threshold and whether it can pin (zero-sum null vector, lens G-9).
2. Place the blackboard's structured families in it: the plane L (all adjacencies are +-(1,-1,-1): seven space-diagonal 7-cycles with coupling s^3, threshold u1^{1/3}); the 33-code plus distance-3 family (hunter-1); the pinwheel; and the local structure of S62, S65, S57, S59 and p* (which windows each contains and how close each is to its threshold at its s).
3. Test the hypothesis 'C1 < 0 comes from time running diagonally': q(111) is the q-mass on space-diagonal steps. Quantify at the named points and across the blackboard pools (${BB}/checks/marginals/pool_s0600.json.gz, pool_s0615.json.gz) how much of q(111) and of the cross term X (and kappa, blackboard basecases-1) sits on space-diagonal windows, and whether a diagonal-window statistic separates the C1 < 0 points better than q(111) itself. Report exact values at the named points.`,
  },
  {
    key: 'basecases_corner',
    prompt: `SEAT: BASECASES x CORNER (small n exactly, and whether F_inf keeps a corner at 1/phi). Write ${CAMP}/seats/basecases_corner.md and code in ${CAMP}/checks/basecases_corner/.
1. Corner at 1/phi (lens next step 1): the per-coordinate slope jumps of -(1/n) log m_n at 1/phi along the lowest known branches are 0.132 (n=1), 0 (n=2), 0.0152 (n=3). For n = 4 and 5, compute exactly the product candidates across 1/phi (p2 x p2, p* x p1, p1 x p1 x p2, p* x p2, p1^4, ...: m of a product is the product of factor m's, so slopes add) using the exact branch formulas from the lens (${LENS}/checks/complex_branches_n1.json, complex_branches_n2.json, complex_branches_n3.json, temporal_junctions_exact.json); determine which candidate is lowest on each side of 1/phi and whether the lowest has a kink there; then search for non-product points near 1/phi that undercut them (FISTA multistart with tensor-structured matvecs at n = 4, s in {0.616, 0.617, 0.618, 0.619, 0.62}; adapt research/08_open_exploration/2026-12-18_c1-at-n4/checks/n4_search.py). State exactly what this implies, and does not imply, about a corner of F_inf at 1/phi.
2. n = 2 across the lens's exact events (0.5635461760, 1/phi, alpha, 0.6714615414, and u1+): confirm exactly that every strict n = 2 minimiser found near each event has C1 > 0 (extend blackboard basecases-3, which covered eight s values) and record C1 and K_T margins on both sides of each event.
3. Control: C9. At n = 1 and n = 2 (81 states), compute F1, F2 across C9's two interior pins (u1(C7) and 1/phi; C9's own u1 = 1/(2cos(pi/9))), check the pin theorem there, and check whether C1 > 0 at C9's strict n = 2 minimisers. Note anything that differs from C7.`,
  },
]

phase('Seats')
const seats = await parallel(SEATS.map(s => () => agent(`${CONTEXT}\n\n${s.prompt}`, { label: 'seat:' + s.key, phase: 'Seats', schema: SEAT_SCHEMA }).then(r => ({ key: s.key, seat: r }))))
const got = seats.filter(x => x && x.seat)
log('seats returned: ' + got.map(x => x.key).join(', ') + (got.length < SEATS.length ? ' (missing: ' + SEATS.map(s => s.key).filter(k => !got.find(g => g.key === k)).join(', ') + ')' : ''))

const GROUPS = [['theory_complex', 'windows'], ['spectral_riemann', 'basecases_corner'], ['hunter_time']]
phase('Verify')
const verdicts = await parallel(GROUPS.map((grp, gi) => () => {
  const mine = got.filter(x => grp.includes(x.key))
  if (!mine.length) return Promise.resolve(null)
  const claims = mine.map(x => ({ seat: x.key, file: x.seat.file, claims: x.seat.claims }))
  return agent(`${CONTEXT}

You are an ADVERSARIAL VERIFIER for seat(s) ${grp.join(' and ')} of ${CAMP}. Read each seat file and the code and outputs it cites. For every claim below, try to refute it: check each proof line by line, and recompute every exact or numerical statement with your OWN independent code (zero shared code: do not import or copy the seats' scripts or the parent campaigns' scripts; use a different method where possible). Every claimed strict local minimiser must be re-certified exactly by you (rational KKT, weights > 0, outside slacks > 0, W_SS positive definite). Default to 'unverified' when you cannot check a claim and to 'partially' when only part survives (say which part). Write ${CAMP}/verify/group${gi + 1}_verdicts.md (one verdict per claim id: verdict, reason, check-script path) and put your scripts in ${CAMP}/verify/group${gi + 1}_*.py with outputs.
Claims (JSON): ${JSON.stringify(claims)}`, { label: 'verify:' + grp.join('+'), phase: 'Verify', schema: VERDICT_SCHEMA }).then(v => ({ group: grp, verdicts: v }))
}))

phase('Integrate')
const integ = await agent(`${CONTEXT}

You are the INTEGRATOR for ${CAMP}. Read seats/*.md and verify/group*_verdicts.md there (seat summaries and verdicts as JSON below). Rewrite ${CAMP}/README.md (keep its header table and fill it: Status closed (2026-12-18), Started, Question, Builds on (both parent campaigns and anything else used), Assumption it breaks), following CONTRIBUTING.md and the format of ${LENS}/README.md: How the round ran; Results (only verifier-confirmed claims as established); What it means (in particular: what changed for SPC and for the F6 route on (u1, 0.6]; whether the complex plane decides the sign of C1; whether F_inf keeps a corner at 1/phi; what the 'time running diagonally' reading adds); Claims table (Claim | Status | Evidence | Independent check | Calibration quartet); Not yet verified (partially confirmed, unverified); Refuted or corrected; Closing summary with what the next campaign should try. If any seat found and a verifier confirmed a below-line strict minimiser with C1 <= 0 inside (u1, 0.6], say so in the first line of Results, exactly and prominently, with both certifications; if a statement in a parent campaign is now wrong, list it under 'Refuted or corrected' with the evidence (do not edit the parent campaigns). Also write ${CAMP}/checks/README.md listing every script in checks/ and verify/ with one line each and how to run it. Do not edit any file outside this campaign folder. Do not commit.
Seat results (JSON): ${JSON.stringify(got)}
Verdicts (JSON): ${JSON.stringify(verdicts.filter(Boolean))}`,
  { label: 'integrate', phase: 'Integrate', schema: { type: 'object', properties: { readme: { type: 'string' }, headline: { type: 'string' }, established: { type: 'array', items: { type: 'string' } }, not_verified: { type: 'array', items: { type: 'string' } }, refuted: { type: 'array', items: { type: 'string' } }, spc_broken_in_window: { type: 'boolean' } }, required: ['readme', 'headline', 'established', 'spc_broken_in_window'] } })

return { seats: got.map(x => ({ key: x.key, headline: x.seat.headline, nclaims: x.seat.claims.length, surprises: x.seat.surprises || [] })), verdicts: verdicts.filter(Boolean).map(v => ({ group: v.group, verdicts: v.verdicts && v.verdicts.verdicts })), integ }
