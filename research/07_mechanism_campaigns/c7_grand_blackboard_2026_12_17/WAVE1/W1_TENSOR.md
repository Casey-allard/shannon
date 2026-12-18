# W1-TENSOR — TENSOR ASYMPTOTIC SPECTRUM (Wave 1 seat memo)

**Seat:** W1-TENSOR · **Timeline:** tree-bba8c42c2ad1a828, task w1-tensor · **Shared task:** task-11  
**Date:** 2026-12-17 · **Wave:** 1 · **Status:** draft for CRO / G1 admission; no corridor movement claimed.  
**Write scope:** this file only (no other file edited; nothing committed).

**Ground truth (fixed):** $3.258840066218353 \le 3.2588407547461085 < \Theta(C_7) \le \vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))=3.3176672073940954$; $\vartheta(C_7)^2=11.006915699018139$, $\vartheta(\overline{C_7})=7/\vartheta(C_7)=1+\sec(\pi/7)=2.109916264174742$, $\sqrt5=2.23606797749979$. Both $\Theta<\vartheta$ and $\Theta=\vartheta$ remain open.

---

## 0. READING RECEIPT, METHOD, PRIOR-ART QUERIES

**Read in full:** `CHARTER.md` (39 lines), `AMENDMENT_1.md` (27), `CROSSREF_PROTOCOL.md` (235), `STAFFING_MATRIX.md` (29), `PHASE0_INTEGRATION.md` (26).  
**Read in part (required packet):** `WAVE1_SEAT_BRIEFS.md` 1–175 (seat row 67; brief 111–115; contract 7–52; frontier slate 22–28); `REDTEAM_PLAN_AUDIT.md` 280–409 (KT-F1 294–297; §5.4–5.5 246–260); `claim_ledger.seed.jsonl` all 38 rows (IDs/statuses checked; C7-HIST-015 is the CONDITIONAL category-C ledger row for the class-A crossing-sum seal; C7-HIST-030 stale note per AMENDMENT_1:23); `memory/WORKING_STATE.md` 1–120 and 430–569; `scripts/calibration_suite.py` 1–90.  
**Baseline:** `HISTORICAL_BASELINE_V2.md` categories B (144–171), C (173–203), E (234–260), live rows 167 and 199, F1 row 469.  
**Closure primary sources read:** `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md` 1–135; `.../phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md` 458–492; `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md` 88–201 (Thm 6, 8, 9; Escape A/B/C); `.../gen1/spectrum/gen1_proposal.md` 120–209 (T-fitting definition); `.../gen2/spectrum/gen2_phase_d.md` 1–110; `.../gen2/redteam/diagnosis_wild.md` 18–37 (R-F379); `.../gen3/spectrum/gen3_proposal.md` 100–168 (S5/S5b); `.../gen3/spectrum/gen3_phase_d.md` 1–78; `research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md` 120–199 (circular graphs, d_Δ, cusp law, division-ring lock); `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md` 178–237 (S30-3C.1 border-subrank seal); `research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild/gen24_wild_report.md` 70–117 (W32.3 circular triple crossing); `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md` 1–110 (admissibility filter; line 104: graph limits not pursued); `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md` 68–131; `.../gen3/spectrum/verify_gen3_spectrum.py` 134–157 (S5(b) SWAP code).  
**External (untrusted, context only):** de Boer–Buys–Zuiddam arXiv:2404.16763 (abstract, §2 d_Δ definition, §4 circle graphs, §7 Problem 7.1); arXiv:2611.38525 abstract; arXiv:2610.20775 abstract/search snippet. No external statement is used as a C7 fact; the Stage-34 circular results are the verified repo evidence.

**Prior-art search (diagnostic; exact query strings).** The stock `scripts/archive_search.py` hardcodes `/home/callard/shannon`; on this macOS host it fails and can rebuild the index in place. Before the Lead's stop notice I ran the same FTS5 index through a locally patched copy of that script (same DB, same ranking); I made no further stock calls after the warning. Exact queries and global hit counts (top hits recorded in the cards' dup_check blocks): `SWAP catalyst` 8; `SWAP crossing wire catalyst` 8; `approximate nonzero-error catalyst` 8; `catalytic wire borrowing` 8; `border subrank` 8; `strictly sub-partition-rank` 8; `asymptotic spectrum distance` 8; `circular graph asymptotic spectrum` 8; `intrinsic graph-semiring valuation` 6; `Escape C graph limit spectral point` 8; `candidate spectral point C7` 8. The CRO should re-run these via `ssh wick ... archive_search.py` for its own log. **No novelty is self-certified here; every novelty verdict is an author assessment left for an independent reviewer.**

**Deliverable content.** F1 adjudication (§2), three mechanism cards (§3: W1-TENSOR-01, -02, -03), one theorem candidate (§4, W1-TENSOR-TC1), one pre-registered kill test (§5, KT-T1, run), one small reproducible compute path (§6 + Appendix A), historical backlink register (§7), cross-seat link register (§8), assumption ledger (§9), link/dup summaries inside cards, and a short report to Lead (§10).

---

## 1. CALIBRATION CONSTANTS AND APPLICABILITY

From `scripts/calibration_suite.py` 19–28 (verbatim values): `THETA_LOWER_C23 = 3.2588407547461085`, `VARTHETA_C7 = 3.3176672073940954`, `VARTHETA_C7_COMP = 7/VARTHETA_C7 = 2.109916264174742`, `THETA_C5 = \sqrt5 = 2.23606797749979`, `HAEMERS_G27_UB = 7.0`, `VARTHETA_G27 = 9.0`.

- **C5 (no over-kill):** $\Theta(C_5)=\sqrt5$, $\alpha(C_5^2)=5$, keyed-flat $C_5^4$ witness size 25; a candidate must not return $<\sqrt5$ on C5 and must not prove $\Theta(C5)<\sqrt5$.
- **G27 (separation positive control):** $\Theta(G_{27})\le7<9=\vartheta(G_{27})$ (Haemers rank 7; Stage 41 Thm CS41-G27-Inertia).
- **vacuity/MH-1:** $uniform^{\otimes k}$ is an exchangeable consistent θ-design for all k (T-01); any condition met by uniform/independent-flat is vacuous.
- **prior-art:** archive_search + exact backlinks + independent duplicate review.
- **W32.3 (triggered for any multiplicative graph functional $\Phi$ with $\Phi(C_7)<\vartheta$):** $\Phi(C_5)=\sqrt5$ and $\Phi(\overline{C_7})\in(7/\vartheta,\sqrt5]=(2.1099162642,\,2.2360679775]$; $\Phi(C_7)\Phi(\overline{C_7})\ge7$; and for $g_\phi(r):=\phi(\overline{K_r})$ the sign triple $\Delta_\phi(2)=0,\ \Delta_\phi(7/3)>0,\ \Delta_\phi(5/2)=0,\ \Delta_\phi(3)=0,\ \Delta_\phi(7/2)<0$ (gen24 §3, Thm W32.3(a); quoted in §7).
- **G0/A38-3:** applies only to code/selection claims; our cards make no coding claim, so **N/A (no code constructed; no zero-conflict claim)**. No claim here asserts a finite alpha value.

---

## 2. F1 ADJUDICATION — REQUIRED BEFORE WAVE 1 WORK

**Question:** is "F1 — Family 379 Escape B/C" still live in the form written in WAVE1_SEAT_BRIEFS:24,112–113?

**Verdict:** **F1 as written is STALE; its named Escape-B primitives are closed at the recorded conditional scope, and its wording must be replaced by two named residues.** This is an adjudication of the written frontier, not a ban on future work.

| F1-named primitive | Latest recorded closure | Recorded scope / status | Survivor? |
|---|---|---|---|
| Pure wire networks / site mean-width / triangle prices | Gen1 Thm 6 (gen1_phase_d.md:116–145): $2^{H_{\rm wire}/W(S)}\ge\operatorname{minrk}_{\overline F}(G)\ge H_f=3.5$ on $C_7$; Gen1 Thm 9 (same file:200; Theorem 9 section) | PROVED (blocked at $\ge3.5$); 3-site triangle price = CVZ $F_\theta$ | **NO — closed at $\ge3.5$; do not re-run** |
| $\mathcal T$-fitting slice rank, $\rho^\theta$, $F_\theta$, partition rank (all orders, all characteristics) | Stage 41 Thms CS41-All-s-PR, CS41-Cross-All-s (STAGE41_REPORT.md:25–26,111); Gen1 Thm 9; Gen2 Thm 10 | CLASS A PERMANENT SEAL **conditional only on Stage 34 T2.1/T2.2(1)** (incl. Step 4 for general $s$) | **NO — all $\ge H_f(C_7)=3.5$; do not re-run** |
| Shifted-crossing sums, ordinary sums, Steiner sites, shared-label $\Delta_A(q)$, border closure, exact catalysts (all $\mathcal T$-fitting) | Gen2 Theorem R-F379 / Thm 11(2)′ (gen2_phase_d.md:25–33; gen2/redteam/diagnosis_wild.md:20–30) | $\frac1b\sum_\ell 2^{(H(\mathcal N_\ell)-H(I_{X,\ell}))/W(S)}\ge H_f^{\overline F}(G)=3.5$, using $\mathrm{pr}$ subadditivity + Thm 10; depends on the same Stage-34/41 partition-rank chain | **NO — covered by the same $\ge3.5$ floor** |
| Approximate nonzero-error catalyst, coherent/1D ($k=1$) | Gen3 Thm S5′(a) (gen3_proposal.md:119–126; gen3_phase_d.md:13–18) | Closed in the explicit joint high-gap regime $D-W(J)\log_2\sqrt{N_S}\to\infty$ and $D-W(J)\log_2(W(J)/W(S))\to\infty$ | **NO in that regime** |
| Approximate nonzero-error catalyst, multi-axis crossing wire ($k\ge2$) | Gen3 S5(b) only gives the SWAP counterexample to the coherent cut-pair lower bound; no bound for this class | **OPEN** — the only surviving Escape-B residue | **YES — W1-TENSOR-01 (new rank–Crofton lemma + conjecture)** |
| Intrinsic graph-limit spectral points outside tensor pullbacks | Gen1 Escape C (gen1_phase_d.md:171–172); Stage 34 circular d_Δ (S34_2:127–175); Step21 spectral_synth README:104 says "not pursued" | No closure theorem touches it; **no explicit evaluable point had been written down** | **YES — W1-TENSOR-02 (conditional mechanism + ansatz)** |

**Adjudication text for the frontier ledger (≤200 words).** "F1 is conditionally suspended in its original wording. On the recorded closure chain, the named Escape-B primitives are not live: pure wire networks (Gen1 Thm 6), all $\mathcal T$-fitting slice/support/quantum/partition-rank functionals (Gen1 Thm 9, Stage 41 CS41-All-s-PR/CS41-Cross-All-s, conditional on S34 T2.1/T2.2(1)), and every ordinary sum incl. shifted-crossing sums, Steiner/shared-label networks, border closure and exact catalysts (Gen2 R-F379 / Thm 11(2)′) all sit at $\ge H_f(C_7)=3.5$. Coherent/1D approximate catalysts are closed by S5′(a) in its stated high-gap regime. Two residues survive: (i) multi-axis crossing-wire approximate catalysts — W1-TENSOR-01; (ii) intrinsic graph-limit spectral points — W1-TENSOR-02. Moreover **every T-fitting tensor-pullback bound in this lineage has floor $H_f(C_7)=3.5>\vartheta(C_7)=3.317667$, so Escape-B cannot by itself decide $\Theta<\vartheta$**; a sub-$\vartheta$ tensor invariant must be strictly sub-partition-rank (F9, W1-TENSOR-03). If S34 T2.1/T2.2(1) fails, the Stage-41 seal reopens — recorded as dependency D-T2.1; no claim here uses it as unconditional."

**Dependency note.** The closure is recorded as CONDITIONAL in C7-HIST-015 / HISTORICAL_BASELINE C01–C02; we do not upgrade it. The superseding AMENDMENT_1:6 wording is accepted ("conditionally suspended pending reconciliation"); this memo supplies the reconciliation and names the surviving residue.

---

## 3. MECHANISM CARDS

### W1-TENSOR-01 — Crossing-wire SWAP approximate catalyst (F1 Escape-B sole residue)

**Evidence card id:** EV-W1-TENSOR-01 · **claim id:** W1-TENSOR-01 · **seat:** W1-TENSOR · **wave:** 1 · **date:** 2026-12-17 · **category:** ["C","B"] · **frontier:** F1  
**Status:** **PROVED finite lemma L1** (rank–Crofton evaluation; verified in this memo for $Q=2..6$) + **CONJECTURE / OPEN** amplification step (CA). Card-level claim status: **CONJECTURE** (the proof-obligation is the missing completion/non-completion theorem).  
**Type:** structural no-go boundary + construction target · **sign:** $H^{rk}(X)-H^{rk}(I_X)<0$ and $H^{rk}(E)-H^{rk}(I_X)=-(2\sqrt2-2)\log_2Q<0$; would prove $\Theta(C_7)\le c<\vartheta$ only if a completion with $c<\vartheta$ exists (no corridor move yet).

#### Statement (exact, quantifiers)

Fix $Q\ge3$ and four sites in convex position in $\mathbb R^2$ with cyclic order $a_L,b_L,a_R,b_R$; wire $a$ joins $a_L$ to $a_R$ and wire $b$ joins $b_L$ to $b_R$ (the two wires cross). On $(\mathbb C^Q)^{\otimes4}$ (axes $(a_L,a_R,b_L,b_R)$) define
$I_X=\delta_{a_L,a_R}\delta_{b_L,b_R}$, $\mathrm{SWAP}=\delta_{a_L,b_R}\delta_{a_R,b_L}$, $E=-\mathrm{SWAP}$, $X=I_X-\mathrm{SWAP}$, so $X-E=I_X$.
Let $H^{\mathrm{rk}}(T;S)=\int_{S^1}\int_{\mathbb R}\log_2\operatorname{rank}_{P_{\omega,t}}(T)\,dt\,d\sigma(\omega)$ be the rank–Crofton integral (normalised so a wire of dimension $q$ and Euclidean length $L$ costs $L\log_2q$, hence $W(\square)=2$).

**Lemma L1 (PROVED by elementary rank computation; Appendix A).** The six hyperplane cuts of $S$ are the four singletons (Crofton weight $w_1=1-1/\sqrt2$ each) and the two adjacent $2|2$ cuts $H_1=(a_L,b_L)\mid(a_R,b_R)$, $H_2=(a_L,b_R)\mid(a_R,b_L)$ (weight $w_2=\sqrt2-1$ each); total $W=2$. The third $2|2$ partition $H_3=(a_L,a_R)\mid(b_L,b_R)$ has intersecting convex hulls and is not a hyperplane cut (weight 0). The exact cut-rank table is

| cut (weight) | $\operatorname{rank}(I_X)$ | $\operatorname{rank}(X)$ | $\operatorname{rank}(E)$ |
|---|---:|---:|---:|
| each of 4 singletons ($w_1$) | $Q$ | $Q$ | $Q$ |
| $H_1$ ($w_2$) | $Q^2$ | $\binom Q2$ | $Q^2$ |
| $H_2$ ($w_2$) | $Q^2$ | $Q^2$ | $1$ |

Therefore, for every $Q\ge2$,
$H^{\mathrm{rk}}(I_X)=2\sqrt2\log_2Q$, $H^{\mathrm{rk}}(X)=2\log_2Q+(\sqrt2-1)\log_2\binom Q2$, $H^{\mathrm{rk}}(E)=2\log_2Q$,
$H^{\mathrm{rk}}(X)-H^{\mathrm{rk}}(I_X)=(\sqrt2-1)\log_2\!\frac{Q-1}{2Q}<0$, and $H^{\mathrm{rk}}(E)-H^{\mathrm{rk}}(I_X)=-(2\sqrt2-2)\log_2Q$.
The last identity reproduces the Gen-3 S5(b) error-gap formula exactly; the first is new here. In particular the rank data **do not force** a positive catalyst excess $B=H(\mathcal N_X)-h_X$: the rank–Crofton lower bound on a network representing $X$ is strictly below $H^{\mathrm{rk}}(I_X)=h_X$ ($h_X=2\sqrt2\log_2Q$ in the same normalisation). This is consistent with (and does not contradict) S5(b)'s cutwise statement about $H_3$; it says that S5(a)'s coherent-orientation proof has no replacement from cut ranks alone.

**Conjecture CA (crossing-catalyst amplification; OPEN).** There exist $Q\ge3$, a $P_3$-fitting $3$-tensor $T$ for $C_7$, and networks $\mathcal N_X,\mathcal N_E$ in the Family-379 closure with $X-E=T\otimes I_X$ whose normalised price satisfies $H_{\mathrm{cat}}(T)/W(S)<H_f(C_7)=3.5$. To move the corridor the completion must in fact satisfy $H_{\mathrm{cat}}(T)/W(S)<\vartheta(C_7)=3.3176672073940954$. CA is a conjecture; the rank–Crofton lemma does not decide it. **This card is a named residual, not a promised corridor move.**

#### Mechanism, invariant, sign

- **Mechanism.** Take $T$ $\mathcal T$-fitting for $C_7$ and add the two crossing wires on a square; use $T\otimes I_X=X-E$ to trade the catalyst cost $h_X$ against the cheaper error network $E$. The coherent cut-pair inequality of S5(a) has a strict deficit on $(H_1,H_2)$: $r_{H_1}(X)/Q^2+r_{H_2}(E)/Q^2=1/2-(Q-2)/(2Q^2)<1/2$ for $Q\ge3$. The integrated rank excess is also negative, $B^{\mathrm{rk}}<0$. This is precisely the "opposite-orientation crossing wire" orientation exclusion in S5(b).
- **Invariant / sign.** $H^{\mathrm{rk}}$ (log₂ rank–Crofton integral). Signs: cut-pair deficit $<0$; $H^{\mathrm{rk}}(E)<H^{\mathrm{rk}}(X)<H^{\mathrm{rk}}(I_X)$ for $Q\ge3$ (with $H^{\mathrm{rk}}(E)=H^{\mathrm{rk}}(X)=2$ at $Q=2$). The sign is *against* the coherent lower bound, not in favour of an established $\Theta$ bound.

#### Formal correspondence — import from traced symmetric monoidal categories / quantum information

- **OBJECT:** two crossing wires = the compact-closed / traced monoidal category diagram with braiding $\mathrm{SWAP}$; $I_X$ is the identity object; $T\otimes I_X$ is catalytic composition; partial-trace ranks are the cut ranks. $X=I_X-\mathrm{SWAP}$ is the difference of the identity and the swap tensor (antisymmetric projector up to factor 2 at $H_1$), the standard compact-closed "crossing" generator.
- **POSITIVITY SIGN:** the coherent cut-pair inequality has deficit $-(Q-2)/(2Q^2)<0$; the integrated rank excess $B^{\mathrm{rk}}=(\sqrt2-1)\log_2((Q-1)/(2Q))<0$. Both are exact signs, not analogies.
- **COMPLEXITY:** exact ranks of $Q^2\times Q^2$ integer matrices for $Q\le6$; Gaussian elimination $O(Q^6)$ per cut, run time <1 s, pure stdlib (Appendix A). General-$Q$ closed forms are read off from the same block structure.
- **ARGUMENT SHAPE:** an exact counterexample to the hypothesis of a proposed lower-bound step (coherent orientation) + a residual existential completion problem. It is *not* a claim that the crossing gadget yields a graph spectral point.

#### Why new after nearest prior (not an analogy claim)

Nearest prior is **Gen3 Thm S5(b)** (gen3_proposal.md:128–131). It records the two cut ranks and the error-gap formula, says the coherent-orientation hypothesis is "essential", and the Phase-D closure says "all algebraic corners are closed and retired from Gen 4" (gen3_phase_d.md:18) — but S5(b) does **not** integrate over the six hyperplane cuts, does **not** state $H^{\mathrm{rk}}(X)<H^{\mathrm{rk}}(I_X)$, and does **not** give $H^{\mathrm{rk}}(X)$ at all. Adding the full rank–Crofton integral makes the surviving residue quantitatively precise (a negative excess $B^{\mathrm{rk}}<0$) and shows that the S5(a) proof's premise $B\ge0$ is not supplied by cut ranks. No earlier record computes the integrated Crofton cost of the SWAP gadget. Author assessment: **EXTENDS** S5(b); independent dup review pending.

#### Falsifiable consequence

Any Escape-B candidate in this lineage must have $k\ge2$ crossing orientation and, by Lemma L1, the rank profile above; in particular any *completed* approximation must at least admit ranks $(\binom Q2,Q^2)$ on the two $2|2$ cuts. If a proposed new Escape-B construction has no such rank profile, it is not this residue. If CA is true, an explicit $Q=3$ completion exists with $H_{\mathrm{cat}}/W<S$ below $3.5$ (and a fortiori a sub-$\vartheta$ one would settle $\Theta<\vartheta$).

#### Kill condition (falsifier)

- **Conceptual:** a proof extending S5(a) to all $k\ge2$ crossing-wire orientations (no coherent-orientation assumption) with the same high-gap conclusion $\ge H_f$ would **kill the residual**; alternatively, a proof that any $P_3$-fitting completion with $X-E=T\otimes I_X$ violates the rank–Crofton lower bound.
- **Measurable (pre-registered, run):** KT-T1 (below). If any asserted closed form or the strict inequality $H^{\mathrm{rk}}(X)<H^{\mathrm{rk}}(I_X)$ fails for some $Q\in\{2,\dots,6\}$, the lemma and the card are killed. It does not fail (Appendix A output). A search for a $Q=3$ completion returning only prices $\ge3.5$ does **not** kill CA (absence of a construction is not a proof); an explicit completion with price $<3.5$ would falsify the "residual is empty" reading and is the first success signal.

#### Minimal test and compute path

- **Pre-registered test KT-T1:** `python3 /tmp/swap_gadget_check.py` (script verbatim in Appendix A; also write it from this file). Inputs: $Q=2,\dots,6$; the six square cuts; weights $w_1=1-1/\sqrt2,\ w_2=\sqrt2-1$. Expected: the printed table; all assertions pass; $H^{\mathrm{rk}}(X)<H^{\mathrm{rk}}(I_X)$ for every $Q$. **PASS threshold:** all asserted identities to $10^{-12}$ and strict inequalities true. **FAIL threshold:** any mismatch or $H^{\mathrm{rk}}(X)\ge H^{\mathrm{rk}}(I_X)$. **Already run:** PASS (see §6). **Cost:** CPU only, <1 s, <10 MB, Python 3 stdlib.
- **Compute path artifact:** the code block in Appendix A is the artifact; expected stdout is quoted in §6. Independent re-run must be by a non-author seat (Verification Lead / W1-CONIC); no self-verification is claimed.

#### Prior art (≥3 exact historical backlinks)

1. `research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/spectrum/gen3_proposal.md:130` — relation: **extends** — target_status: Theorem S5(b), audited airtight in gen3 red-team. Exact quote: `\operatorname{rank}_{H_1}(X) = \binom{Q}{2} = \frac{Q(Q-1)}{2}, \qquad \operatorname{rank}_{H_2}(E) = 1`.
2. `research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/spectrum/gen3_proposal.md:113` — relation: **requires** (scope boundary) — target_status: S5 proposal, GEN3. Exact quote: ``**approximate nonzero-error catalysts** (`catalysts.tex` `eq:catalyst-gap`) as the sole unaudited loophole``.
3. `research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/spectrum/gen3_phase_d.md:18` — relation: **extends** — target_status: banked Tier-2/3 closure. Exact quote: ``Together with Theorem S5(b)'s exact $k=2$ crossing-wire `SWAP` counterexample``.
4. `research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/spectrum/gen2_phase_d.md:10` — relation: **requires** — target_status: Theorem 11(2)′ / R-F379 (conditional on S34 T2.1/T2.2(1)). Exact quote: `any shared-label $\Delta_A(q)$, any border closure, and any exact catalysts`.
5. `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl:15` (C7-HIST-015, category C, **CONDITIONAL**) — relation: **requires** for the closure floor $\ge3.5$ only. The seed row records the conditional all-$s$ partition-rank/crossing-sum seal.

*Note on quote encoding.* The `...` / double-backtick spans are inline-code quotes; the CRO can verify every substring against the file:line locators above (all 16 exact substrings were checked in this session).

#### Cross-seat links (two-way, distinct seats)

- **CITE-TENSOR-OPALG-01** ↔ **W1-OPALG-01** (seat W1-OPALG; card: theta-body domination / tracial theta-ceiling no-go for degree-3 tracial NC sequence). Relation **calibrates** (the OPALG spectral-point boundary). Reply state: **accepted** (received from w1-opalg 2026-12-17). Mirror in citations_out.
- **CITE-TENSOR-SPEC-02** ↔ **W1-SPEC-03** (seat W1-SPEC; card: candidate multiplicative matrix functional in Δ(G), W32.3 window arithmetic and C5/C7/C7bar/G27 calibration values). Relation **calibrates** (rank/Schatten-type restrictions on multiplicative spectral points). Reply state: **accepted** (received from w1-spec 2026-12-17). Note W1-SPEC-03 also has CITE-TENSOR-SPEC-01 with our W1-TENSOR-02.

#### Calibration quartet (mandatory)

- **C5:** N/A — no graph functional or C5 numerical bound is claimed; Lemma L1 is graph-independent finite linear algebra. Any future completion must not derive $\Theta(C5)<\sqrt5$; C5 control untouched.
- **G27:** N/A — C7-specific tensor-network residue; no all-graph multiplicative bound.
- **vac:** PASS — the uniform/flat object does not have the rank profile $(Q,Q,Q)$ on singletons and $(\binom Q2,Q^2)$ on $H_1,H_2$; the conclusion is a strict inequality $H^{\mathrm{rk}}(X)<H^{\mathrm{rk}}(I_X)$, not an identity; no θ-design/exchangeable claim.
- **prior:** PASS — queries in §0; exact backlinks above; nearest prior S5(b) explicitly distinguished; no self-novelty claim.
- **W32.3:** N/A — no multiplicative graph functional is exhibited. **G0/A38-3:** N/A — no code or zero-conflict claim.

#### Dependencies, grader, evidence, dup_check

- **Dependencies:** S5(b) rank data (gen3_proposal.md:129–131; audited); S5′(a) closure scope; R-F379 / Thm 11(2)′ closure map (CONDITIONAL on S34 T2.1/T2.2(1)); **none** of the three is used as an unconditional theorem for $\Theta$. The lemma L1 is self-contained.
- **Grader (independent, non-author):** Verification Lead (W1-VERIFY) with W1-CONIC as independent re-run; author's run is not self-verification.
- **Evidence:** `/tmp/swap_gadget_check.py` run by w1-tensor 2026-12-17, exit 0, stdout in §6; `verified_by` pending independent re-run.
- **dup_check.** Queries: ["SWAP catalyst", "SWAP crossing wire catalyst", "approximate nonzero-error catalyst", "catalytic wire borrowing", "Family 379 catalyst"]. Hits: gen3_proposal.md:111–138,129–131; gen3_phase_d.md:9–21,18; gen3/redteam/diagnosis_spectrum.md:8–19; gen2_phase_d.md:10,117–126; verify_gen3_spectrum.py:134–157; gen1_phase_d.md:166–170. aliases: SWAP catalyst, crossing-wire catalyst, approximate nonzero-error catalyst, catalytic wire borrowing. object_key: `OBJECT=crossing SWAP wires (k=2 catalyst network); POSITIVITY SIGN=cut-pair deficit <0 and integrated rank–Crofton excess <0; COMPLEXITY=exact ranks Q<=6 / <1s stdlib; ARGUMENT SHAPE=exact finite obstruction to a proof step + residual completion conjecture`. nearest_prior: gen3_proposal.md:128–131 (S5(b)) — gives cutwise ranks + gap formula, no integrated Crofton cost, no $B^{\mathrm{rk}}<0$; not identical. reviewer: CRO / delegated independent seat (not author); **verdict: author assessment EXTENDS, independently unconfirmed**; merge_into null.

#### Assumption ledger (card W1-TENSOR-01)

| id | assumption | status / evidence | what would kill it |
|---|---|---|---|
| A01-1 | Rank–Crofton lower bound: for any network $\mathcal N$ representing $T$, $H(\mathcal N)\ge H^{\mathrm{rk}}(T)$ | standard, and follows from $\log\operatorname{rank}_{cut}\le\sum_{e\ crosses} \log q_e$; no external claim | a network with cost below the rank bound |
| A01-2 | S5(b) cut-rank table for $I_X,X,E$ | verified independently in Appendix A for $Q=2..6$; formulas for all $Q$ by block structure | any rank entry mismatch |
| A01-3 | Crofton weights of the square: $w_1=1-1/\sqrt2$, $w_2=\sqrt2-1$, $H_3$ weight 0 | computed by angular integration (Appendix A asserts total W=2; Monte-Carlo 400k gives 0.2928/0.4141); exact values from the piecewise linear integral | a wrong weight would break the exact $E$ gap match to S5(b)'s $-(2\sqrt2-2)\log_2Q$; it matches |
| A01-4 | $B^{\mathrm{rk}}<0$ implies the S5(a) coherent proof cannot cover crossing wires | algebraic identity, verified | a proof deriving $B\ge0$ from rank data |
| A01-5 | CA (existence of a sub-3.5 / sub-θ completion) | OPEN conjecture; not assumed as true | explicit completion (supports) or a general crossing-wire lower-bound theorem (kills) |
| A01-6 | No over-kill of C5 | no C5 bound claimed; C5 gate N/A | any instantiation that returns $<\sqrt5$ |

---

### W1-TENSOR-02 — Escape C: circular-limit spectral transfer (Face I)

**Evidence card id:** EV-W1-TENSOR-02 · **claim id:** W1-TENSOR-02 · **seat:** W1-TENSOR · **wave:** 1 · **date:** 2026-12-17 · **category:** ["B","C"] · **frontier:** F1  
**Status:** **CONDITIONAL** (conditional on the explicitly stated open Circular-Extension Lemma CEL and on monotonicity of $g_\lambda$; candidate curve ansatz is a CONJECTURE, not a constructed spectral point). No corridor move yet.  
**Type:** upper-bound mechanism / structural transfer · **sign:** $\Phi(C_7)=g_\lambda(G_{7/2})=\vartheta(C_7)-\tfrac{3}{32}\lambda<\vartheta(C_7)$ would prove $\Theta(C_7)<\vartheta(C_7)$.

#### Statement (exact, quantifiers)

Let $r=p/q\in\mathbb Q_{\ge2}$ ($p\ge2q$) and let $G_r:=\overline{K_{p/q}}$ be the complement of the circular complete graph on $\mathbb Z_p$ (edges $0<|u-v|_p<q$). Then $G_{5/2}=C_5$, $G_{7/2}=C_7$, $G_{7/3}\cong\overline{C_7}$ and $G_{m/1}=\overline{K_m}$ (`S34_2_DISCONNECTED_4TENSOR_W323.md:129`). Let $\mathcal R_{\mathrm{circ}}$ be the subsemiring of the graph semiring generated by $\{G_r:r\in\mathbb Q_{\ge2}\}$ under disjoint union $\sqcup$ and strong product $\boxtimes$, and let $d_\Delta(G,H)=\sup_{F\in\Delta(\mathcal G)}|\ln F(G)-\ln F(H)|$ (`S34_2:130`).

**Circular-Extension Lemma (CEL) [OPEN — the missing lemma].** Every map $g:\mathcal R_{\mathrm{circ}}\to\mathbb R_{\ge0}$ that is monotone under the cohomomorphism preorder, $\boxtimes$-multiplicative, $\sqcup$-additive and normalised by $g(K_1)=1$ is the restriction of some $\Phi\in\Delta(\mathcal G)$.

**Theorem candidate TC-1 [CONDITIONAL on CEL].** If $g$ is as in CEL and $g(G_{5/2})=\sqrt5$, $g(G_{7/2})<\vartheta(C_7)$, then $\Theta(C_7)\le g(G_{7/2})<\vartheta(C_7)$ (hence $\Theta(C_7)<\vartheta(C_7)$). In particular the required auxiliary sign is $g(G_{7/3})>\vartheta(\overline{C_7})$ (W32.3).

**Candidate circular ansatz (explicit formula).** Put $g_\lambda(G_r):=\vartheta(G_r)+\lambda h(r)$ with
$h(r)=(r-2)(r-\tfrac52)(r-3)(r-\tfrac{13}4)(r-4)\quad(2\le r\le4),\qquad h(r)=0\quad(r\ge4,\ r\le2),$
and $\lambda>0$ small. Exact rational values: $h(2)=h(5/2)=h(3)=h(13/4)=h(4)=0$, $h(7/3)=55/972>0$, $h(7/2)=-3/32<0$, $h(12/5)=102/3125>0$. Hence $\Delta_{g_\lambda}(2)=0$, $\Delta_{g_\lambda}(7/3)>0$, $\Delta_{g_\lambda}(5/2)=0$, $\Delta_{g_\lambda}(3)=0$, $\Delta_{g_\lambda}(7/2)<0$ — exactly the W32.3 triple-crossing sign pattern — and $g_\lambda(G_{7/2})=\vartheta(C_7)-\tfrac{3}{32}\lambda$. **The ansatz is not yet a spectral point:** CEL and monotonicity are not proved (§4 Theorem candidate TC-1 and §5 kill test KT-T2).

#### Mechanism, invariant, sign

- **Mechanism.** A spectral point is a positive $\boxtimes$-multiplicative functional; the rational circular graphs form a one-parameter family converging to $C_7$ from the right in $d_\Delta$ (right-Lipschitz, S34:140). A new point of $\Delta(\mathcal G)$ is specified by an admissible circular curve $g$; CEL would extend it to all finite graphs. The polynomial $h$ is the minimal sign-correct bump with zeros at $2,5/2,3,4$; $\lambda h(7/2)<0$ makes $g_\lambda$ dip below $\vartheta$ only near $7/2$.
- **Invariant / sign.** Window: for any $\Phi$ with $x=\Phi(C_7)<\vartheta(C_7)$ and $\Phi(C_5)=\sqrt5$, W32.3 forces $\Phi(\overline{C_7})=y\in(7/x,\sqrt5]$ (so $y>\vartheta(\overline{C_7})$) and the triple-crossing signs on $r\mapsto g_\Phi(r)$. At $x=3.30$, $y\in(2.121212,2.236068]$; at $x=\Theta_{\rm lo}$, $y\in(2.148003,2.236068]$ (Step21 screen). A point must also satisfy $\Phi(C_7)^2<11.006915699$ on $C_7^{\boxtimes2}$ for the finite test.
- **Expected sign.** $\Delta_\lambda(r)=\lambda h(r)$; near $7/2$ the bump is negative and of order $\lambda$, so a right-Lipschitz bound cannot exclude it: $d_\Delta(G_{7/2+\varepsilon},C_7)\le(4/7)\varepsilon+O(\varepsilon^2)$ is compatible with a fixed small negative dip at $7/2$ only if $g_\lambda$ is not required to approach $\vartheta$ from above; hence the need for CEL rather than continuity alone.

#### Formal correspondence — import from metric geometry / topological dynamics (compactification)

- **OBJECT:** the compact metric space $(\Delta(\mathcal G),d_\Delta)$; circular/fraction graphs are a Cauchy family converging to $C_7$; a spectral point is a character of the preordered semiring, i.e. a point of the Gelfand-type compactification.
- **POSITIVITY SIGN:** the sign triple $(0,+,0,0,-)$ of $\Delta_\phi(r)=g_\phi(r)-g_\vartheta(r)$ plus $xy>7$; positivity of $g_\lambda$ in the window means $g_\lambda(7/2)<\vartheta(C_7)$ while $g_\lambda(7/3)>\vartheta(C_7^c)$.
- **COMPLEXITY:** checking monotonicity of $g_\lambda$ on the recorded rational grid of $\vartheta(G_r)$ (Stage 34 catalog, 44 rationals $p/q\in[2,4],p\le23$) plus the known force-constraints is finite (<1 min CPU, pure LP/scalar checks); evaluating any extension at $C_7^{\boxtimes2}$ is a finite (49-vertex) check.
- **ARGUMENT SHAPE:** compactness + extension of a positive multiplicative functional from a limit submonoid; no tensor-pullback, hence untouched by every Stage 34–41 seal.

#### Why new after nearest prior (not an analogy claim)

Gen1 Escape C (gen1_phase_d.md:171–172) names the route but writes no point. Stage 34 computed $d_\Delta$ for circular graphs (S34_2:127–175) and the exact right-Lipschitz modulus (S34:134–142), but no candidate functional. The Step-21 spectral synthesis explicitly says "**asymptotic spectrum distance / graph limits:** no explicit point construction; not pursued" (spectral_synth/README.md:104). Gen24 Thm W32.3(a) records the necessary triple-crossing sign pattern but no candidate curve. This card supplies (i) the explicit open extension lemma CEL, (ii) the conditional theorem TC-1, (iii) the explicit sign-correct polynomial ansatz $g_\lambda$ with exact rational values, and (iv) the mandatory finite kill test on $C_7^{\boxtimes2}$. Author assessment: **NEW candidate / EXTENDS** the Escape-C record; independent duplicate review pending.

#### Falsifiable consequence

If CEL holds and $g_\lambda$ is monotone on $\mathcal R_{\mathrm{circ}}$, then the extension $\Phi$ must satisfy $\Phi(C_7)=g_\lambda(G_{7/2})=\vartheta(C_7)-0.09375\lambda$ (<$\vartheta$) and $\Phi(C_7^{\boxtimes2})=g_\lambda(G_{7/2})^2<11.0069157$. Any extension also must satisfy $\Phi(G_{27})\le7<9$. Conversely, if for every $\lambda>0$ the curve $g_\lambda$ fails monotonicity on the recorded circular values, the ansatz is dead and the card narrows to CEL alone.

#### Kill condition (falsifier)

- **Conceptual:** a proof that CEL cannot hold, or that any CEL-extension of an admissible $g$ with $g(G_{7/2})<\vartheta$ forces a contradiction with a known graph relation (e.g. $\Phi(C_7)\Phi(\overline{C_7})\ge7$ or monotonicity), kills this mechanism.
- **Measurable (pre-registered KT-T2, not yet run):** on the Stage-34 rational table plus $g_\lambda$ exact rational values, check monotonicity of $r\mapsto\vartheta(G_r)+\lambda h(r)$ for some $\lambda>0$ and the window inequalities. PASS: a $\lambda$ (e.g. $10^{-3}$) for which all recorded monotonicity and window inequalities hold; FAIL: no $\lambda>0$ works on the recorded grid. Any claimed extension must additionally pass $\Phi(C_7^{\boxtimes2})<11.006915699$, $\Phi(C_5)=\sqrt5$, $\Phi(G_{27})\le7$; a failure on any one **kills the point**, not just the ansatz.
- **Finite test from OAI-379 (quoted):** "the point must be evaluable on finite $C_7^{\boxtimes2}$ and give $<\vartheta(C_7)^2=11.0069157$ (and pass C5/G27); a graph-limit object with no finite value is not yet a certificate" (OAI_EVIDENCE_CARDS.md:128). We adopt this as kill criterion: no finite evaluation ⇒ no admission.

#### Minimal test and compute path

- **KT-T2 (pre-registered; not run):** write the Stage-34 $\vartheta(G_r)$ table plus Appendix-B rational h-values into a file; test $g_\lambda$ monotonicity for $\lambda\in\{10^{-4},10^{-3},10^{-2}\}$. Cost <1 min CPU; expected if alive: at least one $\lambda$ passes all order checks. (This is a scalar/partial check, not a proof of CEL.)
- **Compute path for the sign check:** Appendix B (pure stdlib): $h(7/3)=55/972,\ h(7/2)=-3/32,\ h(12/5)=102/3125$; $7/\vartheta=2.109916264174742,\ \sqrt5=2.23606797749979,\ \vartheta(C_7)^2=11.006915699018139$. Run with `python3`; output is quoted in §6. Independent re-run by W1-SPEC / W1-GEOM (both linked).

#### Prior art (≥3 exact historical backlinks)

1. `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:172` — relation: **extends** — target_status: Escape C definition. Exact quote: `Theorems 6, 8, and 9 apply only to invariants pulled back from $\Delta(\mathcal{T}_s)$ via $\mathcal{T}$-fitting $s$-tensors.`
2. `research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md:140` — relation: **requires** — target_status: Thm 34-T2.B1 [PROVED]. Exact quote: `\ln\!\left(1 + \frac{2}{7}\varepsilon\right) \;\le\; d_\Delta(G_{7/2+\varepsilon}, C_7) \;\le\; \ln\!\left(\frac{7 + 2\varepsilon}{7 - 2\varepsilon}\right)`.
3. `research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md:130` — relation: **requires** — target_status: definition (PROVED). Exact quote: `d_\Delta(G, H) \;:=\; \sup_{F \in \Delta(\mathcal{G})} |\ln F(G) - \ln F(H)|.`
4. `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:167` — relation: **extends** — target_status: live open Face I. Exact quote: `Face I: a genuinely new point f∈Δ(G) with f(C₇)<θ, f(C₅)=√5 and f(C̄₇)∈(2.1099,√5] (W32.3)`.
5. `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:104` — relation: **extends** — target_status: prior negative synthesis. Exact quote: `**asymptotic spectrum distance / graph limits:** no explicit point construction; not pursued.`
6. `research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild/gen24_wild_report.md:80` — relation: **requires** — target_status: Thm W32.3(a) (PROVED). Exact quote: `**Triple-Crossing Theorem:** Any $\phi \in \Delta(\mathcal{G})$ breaking Lovász on $C_7$`.

#### Cross-seat links (two-way, distinct seats)

- **CITE-TENSOR-SPEC-01** ↔ **W1-SPEC-03** (seat W1-SPEC; matrix-functional Face I candidate + W32.3 window arithmetic/calibration on C5,C7,C7bar,G27). Relation **calibrates**. Reply state: **accepted** (w1-spec, 2026-12-17). Their W1-SPEC-03 constrains which rank/Schatten-type functionals can enter the window; our card states the circular graph-limit constraint and TC-1.
- **CITE-GEOM-TENSOR-03** ↔ **W1-GEOM-03** (seat W1-GEOM; geometric candidate spectral point, F1). Relation **calibrates**. Reply state: **accepted** (w1-geom, 2026-12-17). Both candidates must pass the same W32.3 window/triple-crossing and finite $C_7^{\boxtimes2}<11.0069157$ test.
- **CITE-TENSOR-GAME-01** ↔ **W1-GAME-02** (seat W1-GAME; complement-sacrifice duality / W32.3-window spectral-point card; candidate two-sided minimax, complement geometric interpolation killed as unsound). Relation **calibrates**. Reply state: **accepted** (w1-game, 2026-12-17). Their W1-GAME-02 is a candidate two-sided minimax in the same window; both must satisfy the W32.3 window/triple-crossing and finite $C_7^{\boxtimes2}<11.0069157$ test.

#### Calibration quartet (mandatory)

- **C5:** PASS — by construction $g_\lambda(G_{5/2})=\vartheta(C_5)+0=\sqrt5$; any extension gives $\Phi(C_5)=\sqrt5$ exactly, no over-kill. (The kill test rejects any candidate yielding $<\sqrt5$.)
- **G27:** N/A for the ansatz (no extension exists yet); **mandatory kill gate if constructed:** $\Phi(G_{27})\le7<9$; a point with $>7$ is dominated on the testbed (Step21 filter).
- **vac:** PASS — $\vartheta$ itself has $\Delta\equiv0$ and does not satisfy the required strict triple-crossing sign; the ansatz has $\Delta_\lambda=\lambda h\not\equiv0$. No uniform/flat object satisfies the conditions; conclusion is not an identity.
- **prior:** PASS — queries §0; six exact backlinks; nearest prior is Stage34 d_Δ + Step21 line 104; explicitly distinguished.
- **W32.3:** PASS as necessary-condition design — window numbers $7/\vartheta=2.109916264174742$, $\sqrt5=2.23606797749979$, $x=3.30\Rightarrow y\in(2.121212,2.236068]$; triple-crossing exact values above.
- **G0/A38-3:** N/A — no code/zero-conflict claim.

#### Dependencies, grader, evidence, dup_check

- **Dependencies:** S34 Thm 34-T2.B1 (PROVED) for the right-Lipschitz modulus and circular graph identities; Gen24 Thm W32.3(a) (PROVED) for the necessary sign pattern; **CEL (OPEN)**; **monotonicity of $g_\lambda$ (OPEN)**. Status is CONDITIONAL on these.
- **Grader (independent):** W1-SPEC and W1-GEOM (both linked, both non-authors); Verification Lead for the finite arithmetic.
- **Evidence:** Appendix-B outputs; no solver; run by w1-tensor; independent re-run pending.
- **dup_check.** Queries: ["asymptotic spectrum distance", "circular graph asymptotic spectrum", "intrinsic graph-semiring valuation", "Escape C graph limit spectral point", "candidate spectral point C7"]. Hits: gen1_phase_d.md:171–172; S34_2:127–152; gen24_wild_report.md:70–95; spectral_synth/README.md:104; HISTORICAL_BASELINE_V2.md:167; OAI_EVIDENCE_CARDS.md:120–128; REDTEAM_PLAN_AUDIT.md:294–297. aliases: fraction graph, circular graph, asymptotic spectrum distance, graph-limit spectral point, Face I point, intrinsic Δ(G) point. object_key: `OBJECT=circular fraction-graph subsemiring + compactness extension to Δ(G); POSITIVITY SIGN=W32.3 triple crossing (0,+,0,0,-), xy>7; COMPLEXITY=monotone curve check on 44 rationals + finite C7^2 evaluation; ARGUMENT SHAPE=semiring functional extension from a limit submonoid`. nearest_prior: Stage34 T2.B1/T2.B2 (computes distance only), Step21 spectral_synth README:104 (explicitly not pursued); none contains CEL, TC-1 or $g_\lambda$. reviewer: CRO / delegated independent seat (not author); **author assessment NEW candidate / EXTENDS; independent verdict pending**; merge_into null.

#### Assumption ledger (card W1-TENSOR-02)

| id | assumption | status / evidence | what would kill it |
|---|---|---|---|
| A02-1 | CEL (extension of circular semiring functional to Δ(G)) | OPEN missing lemma; no proof; quoted as hypothesis | counterexample to CEL or proof of inconsistency |
| A02-2 | $g_\lambda$ monotone ⊠-multiplicative on $\mathcal R_{\mathrm{circ}}$ for some $\lambda>0$ | OPEN; KT-T2 pending; exact scalar values verified | KT-T2 FAIL on recorded grid; or monotonicity violation on any known circular product |
| A02-3 | $\vartheta(G_r)$ values / circular identities | Stage 34 typed table + Thm 34-T2.B1 (PROVED) | numerical mismatch |
| A02-4 | W32.3 triple crossing is necessary for any $\Phi\in\Delta$ with $x<\vartheta,\ c=\sqrt5$ | Thm W32.3(a) (PROVED) | a $\Phi$ violating it (would refute W32.3) |
| A02-5 | Finite test $\Phi(C_7^{\boxtimes2})<11.0069157$ and $\Phi(G_{27})\le7$ | required gates; not yet evaluable | any extension violating either |
| A02-6 | $\vartheta$ is a genuine spectrum point (so $g_\lambda$ is a perturbation of a point) | standard (Lovász; baseline B01) | no—known theorem |

---

### W1-TENSOR-03 — Border-subrank defect functional (strictly sub-partition-rank invariant, F9)

**Evidence card id:** EV-W1-TENSOR-03 · **claim id:** W1-TENSOR-03 · **seat:** W1-TENSOR · **wave:** 1 · **date:** 2026-12-17 · **category:** ["C","E"] · **frontier:** F9 (assigned in AMENDMENT_1:14; same tensor/asymptotic-spectrum roster)  
**Status:** **CONJECTURE** (functional defined; no computed upper bound <$\vartheta$ and no proved lower bound on $\Phi_Q$ beyond soundness). No corridor move.  
**Type:** upper-bound mechanism / spectral point candidate · **sign:** if $\Phi_Q(C_7)<\vartheta(C_7)$ then $\Theta(C_7)\le\Phi_Q(C_7)<\vartheta(C_7)$.

#### Statement (exact, quantifiers)

For an $s$-tensor $T\in(\mathbb C^N)^{\otimes s}$ let $Q(T)$ be its subrank (largest $r$ with $\langle r\rangle_s$ a restriction of $T$) and let $\widetilde Q(T)=\lim_{n\to\infty}Q(T^{\otimes n})^{1/n}$ be its asymptotic subrank (the "border-subrank" object of the frontier wording; a spectral point of Strassen's tensor asymptotic spectrum: monotone under restriction, multiplicative for $\otimes$, $\widetilde Q(\langle r\rangle_s)=r$). For a connected pattern graph $\mathcal T$ on $[s]$, $s\ge3$, define
$\Phi_{\mathcal T}(G):=\inf\{\widetilde Q(T): T\ \mathcal T\text{-fits }G\text{ over }\mathbb C\},\qquad \Psi_{\mathcal T}(G):=\lim_{n\to\infty}\Phi_{\mathcal T}(G^{\boxtimes n})^{1/n}$.
Because $T\mapsto T^{\otimes n}$ maps $\mathcal T$-fitting tensors for $G$ to $\mathcal T$-fitting tensors for $G^{\boxtimes n}$ and $\widetilde Q$ is multiplicative, $\Phi_{\mathcal T}$ is $\boxtimes$-submultiplicative, and $\Theta(G)\le\Psi_{\mathcal T}(G)\le\Phi_{\mathcal T}(G)$ for every $G$: for any $\mathcal T$-fitting $T$ and any independent set $I$, $T\vert_{I^{\otimes s}}$ is diagonal with nonzero diagonal (definition of $\mathcal T$-fitting, gen1_proposal.md:135–143), hence $\widetilde Q(T)\ge|I|$; taking the inf and the Fekete limit gives $\Theta(G)\le\Psi_{\mathcal T}(G)$. The regularization $\Psi_{\mathcal T}$ is the candidate spectral point; $\Phi_{\mathcal T}$ is its finite-copy certificate.

**Conjecture BS (border-subrank beat; OPEN).** For $s=3$, $\mathcal T=P_3$ (star on vertices 1,2,3: the unique maximal $\boxtimes$-closed 3-mode fitting support, gen1_proposal.md:141–149) there is a $P_3$-fitting $3$-tensor $T$ for $C_7$ with $\widetilde Q(T)<\vartheta(C_7)=3.3176672073940954$; then $\Theta(C_7)\le\widetilde Q(T)<\vartheta(C_7)$. A weaker target is $\widetilde Q(T)<3.5=H_f(C_7)$ (outside the Haemers floor); the corridor-moving target is $<3.317667$.

#### Mechanism, invariant, sign

- **Mechanism.** Unlike partition rank (an additive cut-rank invariant, sealed at $\ge3.5$ by CS41-All-s-PR), $\widetilde Q$ is not bounded below by cut-rank products; it is a degeneration-monotone invariant (if $\langle r\rangle_s\le_{\rm deg}T$ then $\widetilde Q(T)\ge r$). The universal lower bound for a fitting tensor is only $\alpha(C_7)=3$. The recorded border-subrank seal (S30-3C.1) applies only to the closed-neighborhood clique tensor $T_G^{(k)}$; it gives $\langle4\rangle_s\le_{\rm deg}T_{C_7}^{(k)}$ for all $k\ge3$, hence $\widetilde Q(T_{C_7}^{(k)})\ge4$. The unsealed object is the infimum over **all** (in particular non-clique, $P_3$-star) $\mathcal T$-fitting tensors — e.g. on $C_7$ the $P_3$-star support has $7\cdot3^2=63$ triples (vs 49 for the clique tensor; gen1_proposal.md:151).
- **Invariant / sign.** $\widetilde Q(T)\ge\alpha(G)$ for every $\mathcal T$-fitting $T$ (restriction to an independent set); target $\widetilde Q(T)<\vartheta$, i.e. a negative gap $\vartheta-\widetilde Q(T)>0$. Positive sign in the other direction: $\Phi_{\mathcal T}(G)\le\widetilde Q(T)$. Required calibration: never $<\sqrt5$ on C5; on G27 a competitive general point must return $\le7$.

#### Formal correspondence — import from algebraic geometry / geometric invariant theory of orbit closures

- **OBJECT:** the $\mathrm{GL}_N^{\times s}$-orbit closure of $T$ in $(\mathbb C^N)^{\otimes s}$ and the degeneration preorder $\le_{\rm deg}$; $\widetilde Q$ is the asymptotic diagonal-subtensor rank (a degeneration-monotone valuation), analogous to a GIT Hilbert–Mumford weight. $T_G^{(k)}$ is a monomial curve; its monomial degenerations are explicit in S30-3C.1.
- **POSITIVITY SIGN:** $\widetilde Q(T)\ge|I|$ for every independent set $I$ (restriction/diagonal axiom), and $\widetilde Q$ is monotone under $\le_{\rm deg}$; target sign $\Phi_{\mathcal T}(C_7)-\vartheta(C_7)<0$.
- **COMPLEXITY:** $P_3$-fitting 3-tensors on $C_7$ have 63 free support entries (49 diagonal/edge-clique + 14 star-neighbour triples); testing a candidate degeneration to $\langle r\rangle$ is finite rational linear algebra / toric feasibility (no solver beyond exact rational); the infimum over all $T$ is an infinite-dimensional nonlinear orbit-closure problem, the honest missing object.
- **ARGUMENT SHAPE:** strictly sub-partition-rank spectral point (non-additive, degeneration-monotone invariant) used to escape the $\ge H_f$ cut-rank ceiling; not an analogy.

#### Why new after nearest prior (not an analogy claim)

Stage 41 names this exact gap: "**Sub-partition-rank asymptotic algebraic tensor invariants:** Border-subrank $\widetilde{Q}(T) < \widetilde{\operatorname{pr}}(T)$ or genuinely non-crossing-sum variational functionals $F_S(T)$ whose internal contractions cannot be bounded by cut-rank products" (M3_CROSS4:477); "**Must break:** use strictly sub-partition-rank invariants (border subrank …) or non-crossing-sum $F_S(T)$ outside the Haemers floor" (STAGE41_REPORT.md:111). Gen1 Escape A (gen1_phase_d.md:160) already named $\widetilde Q<\widetilde{\mathrm{sr}}$ at slack rank. **What is new in this card:** (i) the explicit inf-over-fitting-tensors functional $\Phi_{\mathcal T}$ and its $\boxtimes$-submultiplicative regularization $\Psi_{\mathcal T}$; (ii) the explicit observation that S30-3C.1's $\langle4\rangle$ seal applies only to $T_G^{(k)}$, not to the 63-support $P_3$-star family; (iii) the calibration/window/target statement and kill test. Author assessment: **NEW candidate (EXTENDS Escape-A/F9 wording)**; independent review pending.

#### Falsifiable consequence

If BS holds, there is an explicit $P_3$-fitting $T$ for $C_7$ and a degeneration $T_\varepsilon\to T$ (or a sequence of restrictions) whose diagonal rank exceeds $\vartheta(C_7)$, with $\widetilde Q(T)<\vartheta$. Conversely, if a proof extends S30-3C.1's $\langle4\rangle$ / $H_f$ lower bound from $T_G^{(k)}$ to **all** $\mathcal T$-fitting tensors (or to all $P_3$-fitting 3-tensors), then $\Phi_{\mathcal T}\ge3.5$ and the mechanism is dead for the corridor.

#### Kill condition (falsifier)

- **Conceptual:** a proof that every $\mathcal T$-fitting $s$-tensor (all $s\ge3$, all connected $\mathcal T$) has $\widetilde Q(T)\ge H_f=3.5$ (or $\ge\vartheta(C_7)$) kills BS. The existing S30-3C.1 is not such a proof: it covers $T_G^{(k)}$ only.
- **Measurable:** for a candidate $P_3$-fitting $T$ on $C_7$: compute the flattening ranks and attempt an explicit rational degeneration $\langle r\rangle\le_{\rm deg}T$ for $r=4$ (if it succeeds then this $T$ is useless, $\widetilde Q\ge4$; a $T$ with no such witness is the target). **Kill threshold:** a proof that the $\langle4\rangle$ degeneration succeeds for every $P_3$-fitting $T$; **PASS threshold:** an explicit $T$ and a certified upper bound $\widetilde Q(T)<3.317667$ (or at least $<3.5$).

#### Minimal test and compute path (not run)

- **KT-T3 (pre-registered):** construct a symmetric $P_3$-fitting $3$-tensor $T$ on $C_7$ (63 support entries; use $D_7$-circulant ansatz with 9 orbit parameters), compute the three single-mode flattening ranks and the exact rational nullspace of all 2-mode flattenings; attempt the monomial-degeneration ansatz (exponents $\alpha,\beta,\gamma$ as in S30-3C.1) for $\langle4\rangle$. **Cost:** <1 min CPU, exact rational arithmetic, no solver. **Expected if alive:** the $\langle4\rangle$ ansatz fails for a non-clique $T$ and no obvious $\ge4$ lower bound is available; then the $P_3$ 63-support family is the finite search space for $\widetilde Q<3.5$.
- **Compute path artifact:** code not written in this seat (no run); this is a declared missing computation, not counted as a reproduced result.

#### Prior art (≥3 exact historical backlinks)

1. `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:477` — relation: **extends** — target_status: Stage-41 surviving open frontier. Exact quote: `**Sub-partition-rank asymptotic algebraic tensor invariants:** Border-subrank $\widetilde{Q}(T) < \widetilde{\operatorname{pr}}(T)$`.
2. `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:111` — relation: **extends** — target_status: Class-A seal "must break" column (conditional on S34 T2.1/T2.2(1)). Exact quote: `**Must break:** use strictly sub-partition-rank invariants (border subrank $\widetilde{Q} < \widetilde{\operatorname{pr}}$) or non-crossing-sum $F_S(T)$ outside the Haemers floor.`
3. `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md:187` — relation: **requires/contrasts** — target_status: Thm S30-3C.1 [PROVED]. Exact quote: `For **every** tensor order $k \ge 3$, the closed-neighborhood $k$-clique tensor $T_G^{(k)}$ admits explicit exact monomial degenerations from unit diagonal tensors`.
4. `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md:160` — relation: **extends** — target_status: Escape A (named open). Exact quote: `### Escape A: Asymptotic Partition Rank`.
5. `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md:73` — relation: **extends** — target_status: reconciliation residue. Exact quote: ``**border-subrank** `Q̃ < pr̃` / border closure``.
6. `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:199` — relation: **extends** — target_status: live open C-list. Exact quote: `Strictly sub-partition-rank border tensor invariant (border subrank Q̃<pr̃) or non-crossing-sum F_S(T)`.

#### Cross-seat links (two-way, distinct seats)

- **CITE-TENSOR-CONIC-01** ↔ **W1-CONIC-03** (seat W1-CONIC; F5 non-SOS/proof-complexity card; strictly sub-partition-rank/border-subrank as parallel escape from conic/SDP bounds). Relation **calibrates**. Reply state: **accepted** (w1-conic, 2026-12-17).
- **CITE-TENSOR-NUM-01** ↔ **W1-NUM-02** (seat W1-NUM; characteristic-7 Frobenius/jet-rank mechanism for the F7 fractional-Haemers M2 target). Relation **calibrates** (rank-type spectral-point candidate at the $H_f/F_7$ boundary vs the strictly-sub-partition-rank escape below the Haemers floor). Reply state: **accepted** (w1-num, 2026-12-17).

#### Calibration quartet (mandatory)

- **C5:** PASS (soundness) — $\Theta(C_5)=\sqrt5$ is known; a sound $\widetilde Q$-based upper bound can never return $<\sqrt5$ on C5 because that would contradict $\Theta(C_5)=\sqrt5$. No over-kill claimed; no numerical value computed for C5.
- **G27:** N/A (not evaluated). If a general all-n $\Phi$ is evaluated on $G_{27}$ it must return $\le7<9$; a value $>7$ is dominated on the testbed. Open requirement.
- **vac:** PASS — a uniform/flat object is not a fitting tensor; the definition is an infimum over fitting tensors, not an identity; the target is a strict inequality $\widetilde Q(T)<\vartheta$; $\theta$-design objects do not satisfy the fitting condition.
- **prior:** PASS — queries §0; six exact backlinks; nearest prior is S30-3C.1 (clique tensor only) and Stage-41 open-frontier naming; no prior $\Phi_{\mathcal T}$ or $P_3$-star $\widetilde Q$ computation.
- **W32.3:** PASS as necessary condition if $\Psi_{\mathcal T}$ is a spectral point: it must obey $\Phi(\overline{C_7})\in(2.109916264,2.236067977]$ and the triple crossing. No value yet; if $\Psi$ is not multiplicative it is not a spectral point and only the direct bound $\Theta\le\Phi_G$ (without W32.3) is asserted — then this card is a finite-copy upper-bound mechanism, not a new spectrum point.
- **G0/A38-3:** N/A — no code.

#### Dependencies, grader, evidence, dup_check

- **Dependencies:** S30-3C.1 (PROVED) scope used only for the contrast; S41 CS41-All-s-PR (CONDITIONAL on S34 T2.1/T2.2(1)) used only for the partition-rank floor; $\widetilde Q$ spectral-point definitions (standard, gen1_phase_d.md:97–98; Stage 34 S34_2:123). **No unproved premise is used to assert a $\Theta$ upper bound.**
- **Grader (independent):** W1-CONIC and W1-NUM (both linked, non-authors); Verification Lead for any finite certificate.
- **Evidence:** none reproduced yet (no numerical run); this is a CONJECTURE card. No "verified_by" claim.
- **dup_check.** Queries: ["border subrank", "strictly sub-partition-rank", "asymptotic subrank", "sub-partition rank", "P3 fitting tensor"]. Hits: M3_CROSS4:465–479; STAGE41_REPORT.md:111,124; S30_3_LINEAR_CONJD_IA.md:181–212; gen1_phase_d.md:158–164,200; OAI_EVIDENCE_CARDS.md:73,121,127; baseline:182,199; REDTEAM_PLAN_AUDIT.md:246–260. aliases: border subrank, asymptotic subrank, Q-tilde, degeneration subrank, strictly sub-partition-rank invariant. object_key: `OBJECT=asymptotic subrank Q-tilde of T-fitting s-tensors, inf over fitting tensors; POSITIVITY SIGN=Q-tilde(T)>=alpha(G); target Q-tilde(T)<theta; COMPLEXITY=63-support P3-fitting tensors on C7, rational degeneration feasibility; ARGUMENT SHAPE=non-additive degeneration-monotone spectral point outside partition-rank floor`. nearest_prior: S30-3C.1 (T_G^{(k)} only; gives >=4, no statement on non-clique fitting tensors); Stage-41 frontier naming (no construction). reviewer: CRO / delegated independent seat (not author); **author assessment EXTENDS (new functional + candidate); independent verdict pending**; merge_into null.

#### Assumption ledger (card W1-TENSOR-03)

| id | assumption | status / evidence | what would kill it |
|---|---|---|---|
| A03-1 | $\widetilde Q$ is monotone under restriction and multiplicative under $\otimes$; $\widetilde Q(\langle r\rangle_s)=r$ | standard Strassen asymptotic subrank; cited gen1_phase_d.md:97–98 and S34_2:123 | a counterexample to multiplicativity/monotonicity (not expected) |
| A03-2 | $T\vert_{I^{\otimes s}}$ diagonal with nonzero diagonal for $\mathcal T$-fitting $T$ | proved in gen1_proposal.md:142 (Theorem 3(1)) | a fitting tensor whose restriction to an independent set is not diagonal |
| A03-3 | $\Phi_{\mathcal T}$ is $\boxtimes$-submultiplicative and $\Theta\le\Psi_{\mathcal T}\le\Phi_{\mathcal T}$ | elementary (T⊗T' + multiplicativity) | failure of multiplicativity of $\widetilde Q$ |
| A03-4 | S30-3C.1 only seals $T_G^{(k)}$, leaving $P_3$-star-fitted tensors open | PROVED statement read literally (S30-3C.1) | a proof extending $\langle4\rangle$ degeneration to every $P_3$-fitting tensor |
| A03-5 | BS (exists $P_3$-fitting $T$ with $\widetilde Q(T)<\vartheta$) | OPEN conjecture; not assumed | proof that all fitting tensors have $\widetilde Q\ge3.5$, or $\ge\vartheta$ |
| A03-6 | $\Theta(C_5)=\sqrt5$ calibration | known ground truth | impossible |

---

---

## 4. THEOREM CANDIDATE — W1-TENSOR-TC1 (Circular-limit transfer)

**claim id / node:** W1-TENSOR-TC1 (shares the links, calibration, dependencies and dup_check of W1-TENSOR-02; it is not a separate orphan). **Status:** CONDITIONAL (on CEL and on monotonicity of $g_\lambda$). **Type:** upper-bound / structural theorem candidate. **Frontier:** F1.

**Exact statement.** Let $\mathcal R_{\mathrm{circ}}$ be the $\sqcup$-$\boxtimes$ subsemiring generated by the rational circular graphs $G_r=\overline{K_{p/q}}$ ($r\in\mathbb Q_{\ge2}$), with $G_{5/2}=C_5$, $G_{7/2}=C_7$, $G_{7/3}\cong\overline{C_7}$. Suppose

1. **CEL** (the Circular-Extension Lemma of W1-TENSOR-02): every monotone, $\boxtimes$-multiplicative, $\sqcup$-additive, $K_1$-normalised $g:\mathcal R_{\mathrm{circ}}\to\mathbb R_{\ge0}$ extends to a spectral point $\Phi\in\Delta(\mathcal G)$.
2. $g$ satisfies $g(G_{5/2})=\sqrt5$, $g(G_{7/2})<\vartheta(C_7)$; and (for the concrete ansatz) $g=g_\lambda$ with $g_\lambda(G_r)=\vartheta(G_r)+\lambda h(r)$, $h$ as in W1-TENSOR-02, is monotone on $\mathbb Q_{\ge2}$ for some $\lambda>0$.

**Then** $\Theta(C_7)\le g(G_{7/2})<\vartheta(C_7)$, hence $\Theta(C_7)<\vartheta(C_7)$. Conversely, any $\Phi\in\Delta(\mathcal G)$ with $\Phi(C_7)<\vartheta$ displays $g=\Phi|_{\mathcal R_{\mathrm{circ}}}$ satisfying (1)–(2) up to its own value; TC-1 is a transfer principle, not an existence theorem for $g$.

**Proof-obligation DAG (lemma → conclusion).**
```
L0  G_{7/2}=C_7, G_{5/2}=C_5, G_{7/3}=C7bar   [Stage34 S34_2:129; PROVED]
L1  CEL: g extends to Phi in Delta(G)             [OPEN; the missing lemma]
L2  Zuiddam duality: Theta(G)=min_{Phi in Delta(G)} Phi(G) (and Theta(G)<=Phi(G) for every Phi)  [standard, baseline B01/B09; cite]
L3  Phi(C_7)=g(G_{7/2}) = g_lam(G_{7/2}) = theta(C_7) - (3/32) lam < theta(C_7)   [W1-TENSOR-02 ansatz + L0]
L4  Theta(C_7) <= Phi(C_7) by L2; combine with L3 => Theta(C_7) < theta(C_7).
QED from L1,L2,L3,L4. Missing: L1 (CEL); and the monotonicity scalar check for g_lam.
```

**Missing lemma (named).** CEL, the extension of a positive multiplicative functional from the circular-graph subsemiring to the full graph asymptotic spectrum. It is the only genuinely conceptual gap between the ansatz and a corridor-moving theorem. Secondary missing computation: the monotonicity of $g_\lambda$ on the recorded circular rationals (KT-T2, finite scalar check).

**Dependencies.** Stage34 T2.B1/B2 (PROVED; d_Δ, circular identities, right-Lipschitz); Gen24 W32.3(a) (PROVED; sign pattern and window); Zuiddam evaluation theorem (standard); CEL (OPEN); $g_\lambda$ monotonicity (OPEN). **No unproved premise is hidden:** status remains CONDITIONAL/CONJECTURE.

**Calibration / links / dup_check.** Same as W1-TENSOR-02: C5 by construction √5; G27 gate ≤7 if extended; vacuous test passed (θ has Δ≡0); W32.3 window PASS; 6 exact historical backlinks; three accepted cross-seat links CITE-TENSOR-SPEC-01, CITE-GEOM-TENSOR-03 and CITE-TENSOR-GAME-01; author assessment NEW/EXTENDS, independent reviewer pending. **Path to Θ:** exactly the theorem statement: a proved CEL plus the ansatz gives $\Theta(C_7)<\vartheta(C_7)$ (strict separation; corridor decision).

---

## 5. PRE-REGISTERED KILL TESTS (KT-T1 RUN; KT-T2/T3 DECLARED)

| test | exact command/test | PASS threshold | FAIL threshold | what it kills | cost / result |
|---|---|---|---|---|---|
| **KT-T1 (run)** | `python3 /tmp/swap_gadget_check.py` (Appendix A verbatim) | all asserted cut-rank identities and closed forms hold to $10^{-12}$ for $Q=2,\dots,6$; $H^{rk}(X)<H^{rk}(I_X)$ every Q | any mismatch; or $H^{rk}(X)\ge H^{rk}(I_X)$ | Lemma L1 and the W1-TENSOR-01 numeric basis | <1 s CPU; **PASS** (run 2026-12-17, exit 0) |
| **KT-T2 (declared, not run)** | Stage34 $\vartheta(G_r)$ table + Appendix B: check monotonicity of $g_\lambda$ for $\lambda\in\{10^{-4},10^{-3},10^{-2}\}$; check window inequalities | some $\lambda>0$ satisfies all recorded monotonicity and window constraints | no $\lambda>0$ passes on the recorded grid | the ansatz $g_\lambda$ (not CEL itself) | <1 min CPU; pending |
| **KT-T3 (declared, not run)** | build $D_7$-circulant $P_3$-fitting $3$-tensor $T$ on $C_7$ (63 support entries; 9 orbit parameters); compute flattening ranks; attempt the `\langle4\rangle\le_{\rm deg}T` monomial-degeneration ansatz | no $\langle4\rangle\le_{\rm deg}T$ witness for a non-clique $T$, or an explicit $\widetilde Q(T)<3.3$ certificate | $\langle4\rangle\le_{\rm deg}T$ verified for every $P_3$-fitting $T$ | the W1-TENSOR-03 $P_3$-star search space | <1 min CPU; pending |
| **Admission kill (OAI-379:128)** | any candidate Escape-C point must be evaluable on finite $C_7^{\boxtimes2}$ and give $<11.006915699$ | finite $\Phi(C_7^{\boxtimes2})<11.006915699$ | no finite evaluation, or $\ge$ the value | the whole Escape-C candidate until a finite evaluator exists | cheap; applies to W1-TENSOR-02 |

**KT-T1 full pre-registration.** *Hypothesis:* Lemma L1. *Inputs:* $Q=2,\dots,6$, the six hyperplane cuts and weights $w_1=1-1/\sqrt2,\ w_2=\sqrt2-1$. *Predicted output:* the table in §6; assertions true. *What would falsify the card:* any rank entry not matching the table or $H^{rk}(X)\ge H^{rk}(I_X)$. *What would not threaten it:* a $Q=3$ completion search failing to find a sub-3.5 price (absence of construction ≠ proof of CA); that would only leave CA open.

---

## 6. SMALL REPRODUCIBLE COMPUTE PATH — RESULT (KT-T1, RUN)

**Exact command (after writing Appendix A to `/tmp/swap_gadget_check.py`):**

```
$ python3 /tmp/swap_gadget_check.py
W = 2.0000000000000004
Q=2 singletons(IX,X,E)=(2, 2, 2)  H1=(4, 1, 4)  H2=(4, 4, 1)
     H(IX)=2.828427 H(X)=2.000000 H(E)=2.000000 | H(X)-H(IX)=-0.828427 H(E)-H(IX)=-0.828427
Q=3 singletons(IX,X,E)=(3, 3, 3)  H1=(9, 3, 9)  H2=(9, 9, 1)
     H(IX)=4.482951 H(X)=3.826438 H(E)=3.169925 | H(X)-H(IX)=-0.656513 H(E)-H(IX)=-1.313026
Q=4 singletons(IX,X,E)=(4, 4, 4)  H1=(16, 6, 16)  H2=(16, 16, 1)
     H(IX)=5.656854 H(X)=5.070727 H(E)=4.000000 | H(X)-H(IX)=-0.586128 H(E)-H(IX)=-1.656854
Q=5 singletons(IX,X,E)=(5, 5, 5)  H1=(25, 10, 25)  H2=(25, 25, 1)
     H(IX)=6.567404 H(X)=6.019844 H(E)=4.643856 | H(X)-H(IX)=-0.547561 H(E)-H(IX)=-1.923548
Q=6 singletons(IX,X,E)=(6, 6, 6)  H1=(36, 15, 36)  H2=(36, 36, 1)
     H(IX)=7.311378 H(X)=6.788212 H(E)=5.169925 | H(X)-H(IX)=-0.523166 H(E)-H(IX)=-2.141453
all asserted closed forms hold for Q=2..6
theta= 3.317667207394096 theta^2= 11.006915699018139 7/theta= 2.109916264174742 sqrt5= 2.23606797749979
```

**Inputs:** pure integer arrays for $Q=2,\dots,6$; no solver, no random sample, no float-dependent rank decision (rank is computed by Gaussian elimination mod $10^9+7$; these 0/±1 matrices have exact rank over Q, and the closed forms pin all Q). **Outputs/artifact:** the stdout above; source verbatim in Appendix A. **Expected:** exact table; all 4 assertions per Q pass. **Independent re-run:** pending — send Appendix A to Verification Lead or W1-CONIC; "verified_by" is not set until then. **Cost:** CPU only, <1 s, <10 MB.

**Appendix-B scalar check (run):** $h(7/3)=55/972\approx0.0565843621$, $h(7/2)=-3/32=-0.09375$, $h(12/5)=102/3125=0.03264$, $h(13/4)=0$, $h(2)=h(5/2)=h(3)=h(4)=0$; $\vartheta(C_7)^2=11.006915699018139$; $7/\vartheta=2.109916264174742$; $\sqrt5=2.23606797749979$; at $x=3.30$ the window is $(2.121212,2.236068]$. Source: Appendix B.

---

## 7. HISTORICAL BACKLINK REGISTER (exact path:line; quotes in card blocks)

All locators below were opened in this session; every quoted substring was machine-checked as an exact substring of the cited source line before writing (lengths ≤240 chars; quote registers in §3). Target status is copied from the source's recorded status, never upgraded.

| card | locator | relation | target_status (as recorded) | shortened anchor (exact quote in card) |
|---|---|---|---|---|
| 01 | `upper_attack_v6/gen3/spectrum/gen3_proposal.md:130` | extends | Theorem S5(b) (audited) | `rank_{H_1}(X) = binom(Q,2) ... rank_{H_2}(E) = 1` |
| 01 | `upper_attack_v6/gen3/spectrum/gen3_proposal.md:113` | requires | S5 scope | `approximate nonzero-error catalysts ... sole unaudited loophole` |
| 01 | `upper_attack_v6/gen3/spectrum/gen3_phase_d.md:18` | extends | banked Tier-2/3 | `Together with Theorem S5(b)'s exact $k=2$ crossing-wire ...` |
| 01 | `upper_attack_v6/gen2/spectrum/gen2_phase_d.md:10` | requires | Thm 11(2)′ / R-F379 (CONDITIONAL) | `any shared-label ..., any border closure, and any exact catalysts` |
| 01 | `c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl:15` | requires | C7-HIST-015 CONDITIONAL | `"claim_id":"C7-HIST-015" ... "status":"CONDITIONAL"` |
| 02 | `upper_attack_v6/gen1/spectrum/gen1_phase_d.md:172` | extends | Escape C (open) | `Theorems 6, 8, and 9 apply only to invariants pulled back ...` |
| 02 | `stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md:140` | requires | Thm 34-T2.B1 PROVED | `ln(1+2eps/7) ≤ d_Delta(...) ≤ ln((7+2eps)/(7-2eps))` |
| 02 | `.../S34_2_DISCONNECTED_4TENSOR_W323.md:130` | requires | definition PROVED | `d_Delta(G,H) := sup ...` |
| 02 | `c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:167` | extends | live open Face I | `Face I: a genuinely new point f∈Δ(G) ...` |
| 02 | `socratic_step21_breakthrough/spectral_synth/README.md:104` | extends | prior negative synthesis | `asymptotic spectrum distance / graph limits: no explicit point construction; not pursued.` |
| 02 | `upper_attack_v6/gen24/wild/gen24_wild_report.md:80` | requires | Thm W32.3(a) PROVED | `**Triple-Crossing Theorem:** Any phi ... breaking Lovasz on C7 ...` |
| 03 | `stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:477` | extends | surviving open frontier | `**Sub-partition-rank asymptotic algebraic tensor invariants:** ...` |
| 03 | `stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md:111` | extends | class-A seal "must break" | `**Must break:** use strictly sub-partition-rank invariants ...` |
| 03 | `stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md:187` | contrasts | Thm S30-3C.1 PROVED | `For every tensor order k≥3, the closed-neighborhood k-clique tensor ...` |
| 03 | `upper_attack_v6/gen1/spectrum/gen1_phase_d.md:160` | extends | Escape A (open) | `### Escape A: Asymptotic Partition Rank` |
| 03 | `c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md:73` | extends | reconciliation residue | `**border-subrank** Q̃ < pr̃ / border closure` |
| 03 | `c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:199` | extends | live open C-list | `Strictly sub-partition-rank border tensor invariant (border subrank Q̃<pr̃) ...` |

*Each card has ≥3 distinct-source backlinks (01: 5; 02: 6; 03: 6), covering at least two distinct archive files per counting rule.* This table's last column is intentionally a shortened pointer only: the exact quote to verify is the single contiguous substring in the card block (§3), length and location listed in Appendix C.

---

## 8. CROSS-SEAT LINK REGISTER (accepted two-way; distinct seats per card)

| cite_id | our claim | target seat / claim | relation | reply state |
|---|---|---|---|---|
| **CITE-TENSOR-OPALG-01** | W1-TENSOR-01 | W1-OPALG / **W1-OPALG-01** (theta-body domination / tracial theta-ceiling) | calibrates | **accepted** (w1-opalg, 2026-12-17) |
| **CITE-TENSOR-SPEC-02** | W1-TENSOR-01 | W1-SPEC / **W1-SPEC-03** (matrix-functional Face I candidate; W32.3 calibration) | calibrates | **accepted** (w1-spec, 2026-12-17) |
| **CITE-TENSOR-SPEC-01** | W1-TENSOR-02 | W1-SPEC / **W1-SPEC-03** | calibrates | **accepted** (w1-spec, 2026-12-17) |
| **CITE-GEOM-TENSOR-03** | W1-TENSOR-02 | W1-GEOM / **W1-GEOM-03** (geometric candidate spectral point, F1) | calibrates | **accepted** (w1-geom, 2026-12-17) |
| **CITE-TENSOR-GAME-01** | W1-TENSOR-02 | W1-GAME / **W1-GAME-02** (complement-sacrifice duality / W32.3-window spectral-point card) | calibrates | **accepted** (w1-game, 2026-12-17) |
| **CITE-TENSOR-CONIC-01** | W1-TENSOR-03 | W1-CONIC / **W1-CONIC-03** (F5 non-SOS/proof-complexity parallel escape) | calibrates | **accepted** (w1-conic, 2026-12-17) |
| **CITE-TENSOR-NUM-01** | W1-TENSOR-03 | W1-NUM / **W1-NUM-02** (char-7 Frobenius/jet-rank F7 fractional-Haemers M2 target) | calibrates | **accepted** (w1-num, 2026-12-17) |

Per-card distinct-seat counts: W1-TENSOR-01 → OPALG-01, SPEC-03 (2); W1-TENSOR-02 → SPEC-03, GEOM-03, GAME-02 (3); W1-TENSOR-03 → CONIC-03, NUM-02 (2). W1-SPEC-03 is cited by both 01 and 02 under distinct cite_ids. **No link recorded with:** W1-IT (declined: no matching F1 card), W1-TCS (declined: conic proof system not related; suggested W1-CONIC), W1-STAT (declined: no overlap), W1-GEOM-01/-02 (declined by GEOM: no relation), W1-OPALG-02/03 (no link recorded). These declines are recorded here so no pending claim is counted.

---

## 9. GLOBAL ASSUMPTION LEDGER, DEPENDENCIES, UNRESOLVED BLOCKERS

**Dependency DAG (seals).** `S34 T2.1/T2.2(1)` [conditional premise] → `Stage41 CS41-All-s-PR, CS41-Cross-All-s` (all T-fitting partition rank ≥ H_f; conditional) and → `Gen2 R-F379 / Thm 11(2)′` (ordinary sums + exact catalysts; conditional). `Gen1 Thm 6` and `Gen1 Thm 9` stand without that dependency. `Gen3 S5′(a)` is conditional on its stated high-gap regime. **None of these is needed unconditionally for Lemma L1, CEL, or $\Phi_{\mathcal T}$.** They only fix the closure map/adjudication.

| id | assumption | where used | status | falsifier |
|---|---|---|---|---|
| G-1 | S34 T2.1/T2.2(1) (general-$s$ Step 4) | F1 closure map / floor 3.5 | CONDITIONAL (C7-HIST-015) | failure of the Stage-34 statement reopens the seal |
| G-2 | Stage-41 Thm CS41-All-s-PR & Cross-All-s | F1 closure map | CLASS-A, conditional on G-1 | an all-field/all-order counterexample |
| G-3 | R-F379 / Thm 11(2)′ (ordinary sums, exact catalysts) | F1 closure map | conditional on G-1 via pr≥minrk / Thm10 | an ordinary-sum T-fitting tensor with price <H_f |
| G-4 | S5′(a) coherent/1D closure in joint high-gap regime | F1 closure map | conditional on high-gap scaling | price <H_f in that regime |
| G-5 | Family 379 price axioms are the intended frame (external OAI-379 UNVERIFIED) | W1-TENSOR-01 framing | external, UNVERIFIED | not needed for Lemma L1; only for reading CA as a 379 statement |
| G-6 | CEL (circular extension) | W1-TENSOR-02, TC-1 | **OPEN missing lemma** | counterexample to extension |
| G-7 | $g_\lambda$ monotone (KT-T2) | W1-TENSOR-02, TC-1 | **OPEN scalar check** | no $\lambda>0$ on recorded grid |
| G-8 | $\widetilde Q$ monotone/multiplicative; restriction-diagonal lemma | W1-TENSOR-03 | standard (Strassen; gen1_proposal.md:142) | multiplicativity counterexample (not expected) |
| G-9 | BS ($P_3$-fitting $\widetilde Q<\vartheta$) | W1-TENSOR-03 | **OPEN conjecture** | proof all fitting $\widetilde Q\ge3.5$ |
| G-10 | C5/G27/W32.3 controls | all | fixed ground truth | impossible |
| G-11 | calibrated weights $w_1=1-1/\sqrt2,\ w_2=\sqrt2-1$ | W1-TENSOR-01 | analytic + numerical (Appendix A) | mismatch exposed by exact gap formula; matches |

**Unresolved blockers (honest).** (B1) CEL is unproved — without it $g_\lambda$ is merely a curve on $\mathcal R_{\mathrm{circ}}$. (B2) $g_\lambda$ monotonicity is untested; KT-T2 can kill it. (B3) No explicit Escape-C point evaluates on $C_7^{\boxtimes2}$; OAI-379:128 kill applies. (B4) No $P_3$-fitting tensor $T$ has $\widetilde Q(T)<\vartheta$ certified; KT-T3 unrun. (B5) The remaining Escape-B crossing-catalyst completion is open (CA). (B6) S34 T2.1/T2.2(1) is a standing conditional premise for the closure map. **No corridor move; the ground truth is unchanged.**

---

## 10. SHORT REPORT TO LEAD (seat W1-TENSOR)

**W1-TENSOR receipt.** Read CHARTER, AMENDMENT_1, CROSSREF_PROTOCOL (incl. §2–§7), WAVE1_SEAT_BRIEFS, HISTORICAL_BASELINE_V2 B/C/E + live rows, claim_ledger.seed.jsonl, WORKING_STATE; closure sources Stage 41, Gen 1–3 spectrum/red-team, Stage 34 circular, Stage 30 C.3, Gen 24 W32.3, Step-21 spectral synthesis, OAI §1.1. **F1 adjudicated:** original Escape-B wording is stale; pure wires, all T-fitting slice/support/quantum/partition rank, ordinary/shifted-crossing sums, border closure and exact catalysts are recorded closed at ≥H_f=3.5 (conditional S34 T2.1/T2.2(1)); S5′ closes coherent approximate catalysts. **Residues:** multi-axis crossing-wire approximate catalysts (W1-TENSOR-01), Escape-C graph-limit points (W1-TENSOR-02), F9 border-subrank Φ_Q (W1-TENSOR-03). **Cards:** 01 exact rank–Crofton Lemma L1 (H^rk(X)=2logQ+(√2−1)log C(Q,2)<2√2logQ=H^rk(I_X), negative excess) + CA; 02 CEL-conditional TC-1 + exact g_λ triple-crossing ansatz; 03 border-subrank functional + BS. **Theorem candidate:** W1-TENSOR-TC1. **KT-T1 run PASS** (Q=2..6, exit 0). **Links:** ≥5 exact historical per card; 7 accepted cross-seat links (OPALG-01, SPEC-03×2, GEOM-03, GAME-02, CONIC-03, NUM-02). **Blockers:** CEL, g_λ monotonicity, no explicit finite C7² evaluator. **Corridor unchanged; no commit.**

---

## APPENDIX A — `swap_gadget_check.py` (verbatim; run KT-T1)

```python
#!/usr/bin/env python3
# W1-TENSOR compute path A (pure stdlib, CPU < 1 s).
# Exact cut ranks and rank-Crofton costs for the S5(b) crossing-wire SWAP gadget.
import itertools
from math import log2, cos, pi, sqrt

def rank_mod(M, p=1000000007):
    M = [row[:] for row in M]; n = len(M); m = len(M[0]); r = 0
    for c in range(m):
        piv = next((i for i in range(r, n) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(n):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(m)]
        r += 1
        if r == n: break
    return r

def build(Q):
    IX = {}; SW = {}
    for i in range(Q):
        for j in range(Q):
            IX[(i, i, j, j)] = 1          # delta(aL,aR) delta(bL,bR)
            SW[(i, j, j, i)] = 1          # delta(aL,bR) delta(aR,bL)
    keys = set(IX) | set(SW)
    X = {k: IX.get(k, 0) - SW.get(k, 0) for k in keys}
    E = {k: -SW.get(k, 0) for k in SW}
    return IX, X, E

def cut_rank(T, Q, A, B):
    A = sorted(A); B = sorted(B); rows = []
    for a in itertools.product(range(Q), repeat=len(A)):
        row = []
        for b in itertools.product(range(Q), repeat=len(B)):
            idx = [None] * 4
            for pos, val in zip(A, a): idx[pos] = val
            for pos, val in zip(B, b): idx[pos] = val
            row.append(T.get(tuple(idx), 0))
        rows.append(row)
    return rank_mod(rows)

# Axes 0=aL,1=aR,2=bL,3=bR. Convex square, cyclic order aL,bL,aR,bR.
# Six hyperplane cuts: four singletons and H1=(aL,bL)|(aR,bR), H2=(aL,bR)|(aR,bL).
# H3=(aL,aR)|(bL,bR) is not a hyperplane cut (the convex hulls intersect).
# Crofton weights (W=2, the square half-perimeter):
#   2|2 adjacent cuts: sqrt(2)-1 = 0.414213562373;  1|3 singleton cuts: 1-1/sqrt(2) = 0.292893218813
w2 = sqrt(2) - 1
w1 = 1 - 1/sqrt(2)
singletons = [({0}, {1,2,3}), ({1}, {0,2,3}), ({2}, {0,1,3}), ({3}, {0,1,2})]
edgecuts = [({0,2}, {1,3}), ({0,3}, {1,2})]
cuts = singletons + edgecuts
weights = [w1]*4 + [w2]*2
W = sum(weights)
print('W =', W)
for Q in [2, 3, 4, 5, 6]:
    IX, X, E = build(Q)
    tab = [(cut_rank(IX, Q, *c), cut_rank(X, Q, *c), cut_rank(E, Q, *c)) for c in cuts]
    def H(j): return sum(weights[i] * log2(max(1, tab[i][j])) for i in range(6))
    HIX, HX, HE = H(0), H(1), H(2)
    print(f'Q={Q} singletons(IX,X,E)={tab[0]}  H1={tab[4]}  H2={tab[5]}')
    print(f'     H(IX)={HIX:.6f} H(X)={HX:.6f} H(E)={HE:.6f} | H(X)-H(IX)={HX-HIX:+.6f} H(E)-H(IX)={HE-HIX:+.6f}')
    assert all(tab[i] == tab[0] for i in range(4)), (Q, tab)
    assert tab[4] == (Q*Q, Q*(Q-1)//2, Q*Q) and tab[5] == (Q*Q, Q*Q, 1), (Q, tab)
    assert abs(HIX - 2*sqrt(2)*log2(Q)) < 1e-12
    assert abs(HX - (2*log2(Q) + (sqrt(2)-1)*log2(Q*(Q-1)//2))) < 1e-12
    assert abs(HE - 2*log2(Q)) < 1e-12
    assert abs((HX-HIX) - (sqrt(2)-1)*log2((Q-1)/(2*Q))) < 1e-12
    assert HX < HIX and HE <= HX and (Q == 2 or HE < HX)
print('all asserted closed forms hold for Q=2..6')
th = 7*cos(pi/7)/(1+cos(pi/7))
print('theta=', repr(th), 'theta^2=', repr(th*th), '7/theta=', repr(7/th), 'sqrt5=', repr(sqrt(5)))
```

**Expected run time:** <1 s; **expected output:** exactly the block in §6 (line "W = 2.0000000000000004" is float round-off from summation; $W=2$ exactly).

## APPENDIX B — g_lambda scalar sign and window check (run, pure stdlib)

```python
from fractions import Fraction as F
from math import cos, pi, sqrt
h = lambda r: (r-2)*(r-F(5,2))*(r-3)*(r-F(13,4))*(r-4) if r <= 4 else F(0)
for r in [F(2), F(7,3), F(12,5), F(5,2), F(3), F(13,4), F(7,2), F(4), F(5)]:
    print(r, h(r), float(h(r)))
th = 7*cos(pi/7)/(1+cos(pi/7))
print('theta', th, 'theta^2', th*th, '7/theta', 7/th, 'sqrt5', sqrt(5))
print('window at x=3.30:', 7/3.30, sqrt(5))
```
Output (run): $h(7/3)=55/972,\ h(7/2)=-3/32,\ h(12/5)=102/3125,\ h(13/4)=0$; $h(2)=h(5/2)=h(3)=h(4)=h(5)=0$; $\vartheta=3.317667207394096,\ \vartheta^2=11.006915699018139,\ 7/\vartheta=2.109916264174742,\ \sqrt5=2.23606797749979$; window at $x=3.30$ = $(2.121212,2.236067]$. **Note:** the $\theta$ value here is float; the certified value from baseline/calibration_suite is $3.3176672073940954$.

## APPENDIX C — QUOTE VALIDATION LOG (exact substring checks)

Every quote used in §3 was checked by `source.find(quote) >= 0` (with quote length ≤240) against the cited file; locations: gen3_proposal.md:113 (106 chars), :130 (103); gen3_phase_d.md:18 (77); gen2_phase_d.md:10 (75); M3_CROSS4:477 (77); STAGE41_REPORT.md:111 (179); S30_3_LINEAR_CONJD_IA.md:187 (163); gen1_phase_d.md:160 (39), :172 (125); S34_2:130 (77), :140 (155); HISTORICAL_BASELINE_V2.md:167 (90), :199 (102); spectral_synth/README.md:104 (93); gen24_wild_report.md:80 (88); OAI_EVIDENCE_CARDS.md:73 (46). **All 16 anchors OK.**

## APPENDIX D — CROSS-REFERENCE SUMMARY FOR CRO / PMO

- **Claim IDs:** W1-TENSOR-01, W1-TENSOR-02, W1-TENSOR-03, W1-TENSOR-TC1 (shares link/calibration block with 02).
- **Card count:** 3 mechanism cards. **Theorem candidate:** 1 (TC-1). **Kill test:** KT-T1 run (PASS); KT-T2/KT-T3/Admission declared. **Compute path:** Appendix A (run; stdout §6; cost <1 s) + Appendix B (run).
- **Historical backlinks:** 01: 5; 02: 6; 03: 6 (distinct source files). **Cross-seat:** 01: CITE-TENSOR-OPALG-01, CITE-TENSOR-SPEC-02; 02: CITE-TENSOR-SPEC-01, CITE-GEOM-TENSOR-03, CITE-TENSOR-GAME-01; 03: CITE-TENSOR-CONIC-01, CITE-TENSOR-NUM-01.
- **Independent reviewers to assign:** duplicate check (not author); numeric re-run of Appendix A (Verification Lead or W1-CONIC); KT-T2/KT-T3 owners.
- **Files touched:** only `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_TENSOR.md`. **Commit:** none (per dispatch).
- **For Lead:** feed F1 adjudication (§2) into the frontier ledger; decide whether the F9 border-subrank card stays in W1-TENSOR or is reassigned; record CEL as the named missing lemma of the Escape-C residue; register the 7 cross-seat links and the pending independent reviews.

## APPENDIX E — STATUS HONESTY LEDGER

- **PROVED here:** Lemma L1 (rank–Crofton evaluation, exact identities for all $Q\ge2$; computer-verified $Q=2..6$). Weight derivation exact by angular integration; $E$ gap matches S5(b) exactly.
- **PROVED elsewhere, used only at recorded status:** Stage34 circular identities/Thm 34-T2.B1 (d_Δ right-Lipschitz); Thm W32.3(a); Thm S30-3C.1; Gen1 Thm 6/9; Gen2 R-F379 / Thm 11(2)′; Stage41 CS41-All-s-PR & Cross-All-s (conditional on S34 T2.1/T2.2(1)); Gen3 S5/S5′(a) within its high-gap regime.
- **CONDITIONAL:** W1-TENSOR-02 / W1-TENSOR-TC1 on CEL + g_λ monotonicity.
- **CONJECTURE:** CA (W1-TENSOR-01); BS (W1-TENSOR-03); existence of any $\Phi\in\Delta$ in the W32.3 window remains open (no point claimed).
- **REFUTED / superseded in this memo:** the stale F1 wording ("shifted crossings, border closure, catalytic wire borrowing" all live) — closed at recorded conditional scope per §2. No prior claim is upgraded.
- **No corridor movement.** Both branches remain open.