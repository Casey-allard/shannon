# OPERATION C₇ CRASH — PHASE 3: CERTIFY THE M1 MECHANISM (and the T6 / support tests)

**Opened:** 2026-12-16 ~22:35 ET · **Anchor:** origin/main 9bdadb2 (Phase 2 synthesis) · **Goal:** execute Phase 2 next actions: certify or kill the leading mechanism.

**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

**Read first:** PHASE2_SYNTHESIS.md (mechanism cards M1–M5), phase2/entropy-mechanism/README.md, phase2/proof-architect3/README.md, phase2/red-team3/README.md, phase1/itgap-proof/README.md, phase1/bias-sdp/README.md.

## The plan being executed (from Phase 2, "one bet" = M1)

**M1 — IT-GAP via log-concavity.** For every n, m_n(s)=min_{p∈Δ} pᵀW_s^{⊗n}p. If (i) m_n is log-concave on [u1,1] (or P1 block saturation reduces to n=2), and (ii) Δ_n(s)≥c>0 on [u1,s0], then Θ≤θ exp(−(1−u1/s0)F_{s0}^{−1}(c)).
Known: n=2 exact rational two-phase minimiser (support 21 on [u1,s*], 20 on [s*,.60], s*=.5635461759667169); SymPy/Sturm LC on both phases; Δ₂ .224005→.181535; new H₂ bound Δ≥η/n with min .14164; conditional Θ≤3.30981. P1 n=6 KKT.
Missing: (A) **global optimality of the n=2 branch** (DNN gap t*=2.405e−3; K1/copositive next); (B) **P1 block saturation or LC for all n**; (C) **SP for n≥5**.

**T6 / support tests:** d=3 BC_diag at δ=.54596 over all 19 orbits (untested); support-conditional Lasserre-2 at n=2 (does adding bias/support constraint to Las₂ give 10?).

**θ-rank fallback:** τ(C7ⁿ)≤T infinitely often ⇒ Θ=L_T; data τ=(2,≥3,≥3,≥3).

## Phase-3 tasks
1. **m1-global-cert:** prove/verify global optimality of the n=2 coupling-constant minimiser. Try K1/copositive/SOS/dual certificate; exact rational certificate if possible; analytic argument via KKT/spectral structure. A failed attempt must locate the exact obstruction.
2. **m1-lc:** prove or refute log-concavity of m_n(s) for all n, and/or P1 block saturation; use the envelope–response identity (log m)″=(Var−E)/s² − gᵀH^{−1}g/m; look for counterexamples on small graphs; refine the proof obligation.
3. **m1-sp5:** compute SP for n=5: Δ₅(s) at several s, verify the product candidate p₁⊗p₂⊗p₂, search for better minima, and try to prove a lower bound. Also check whether P1 holds at n=5 (extremal) beyond KKT.
4. **t6-bias:** run T6 (d=3 BC_diag at δ=.54596 over all 19 orbits) and the support-conditional Las₂ n=2 test; combine with any bias/√ support facts. If T6 cuts, assess whether a bias mechanism revives.
5. **theta-rank:** reopen θ-rank / uniform Positivstellensatz: compute what is computable (τ(2), τ(3)), clarify the AG-1 theorem and whether a uniform τ bound or L_T<θ can be approached; check the A41-1 residual condition.
6. **phase3-redteam:** audit Phase 2's M1 claims and Phase 3 computations; try to kill M1; verify numbers (DNN gap, Sturm proof, P1 KKT, SP). List 5 assumptions nobody tested.
7. **wild-fallback:** if M1 stalls, look for a new mechanism (maybe from θ-rank, support-conditional, homology, bias, or entirely new); generate 5+ fusions and pick the best.

Work on wick (ssh wick; /home/callard/shannon). Write only in phase3/<seat>/README.md; no commits (lead integrates); CPU only; no RTX 4090. Claim your team task; complete. Tag claims; use archive_search; no arbitrary caps.
