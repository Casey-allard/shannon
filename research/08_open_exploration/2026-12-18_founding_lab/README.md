# Founding laboratory: operator-Delsarte no-go and the theta split-closure candidate

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2026-12-18 (whiteboard session 2026-12-17; migrated to this schema on 2026-12-18) |
| Question | Does some fixed-depth split closure of the Lovász theta body have exponential rate below vartheta(C_7), or is every fixed-depth closure theta-tight? |
| Builds on | `WHITEBOARD.md`, `QUESTIONS.md`, `seats/adversary.md` in this folder; `docs/DISCOVERY_GUIDE.md`; `memory/WORKING_STATE.md`; `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6_INTEGRATION.md`; `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md` |
| Assumption it breaks | The candidate is a convex outer hierarchy that starts from the theta body TH(C_7^n) and adds integer split disjunctions. It leaves the constant-degree Delsarte/SDP family, uses no fixed-level Lasserre/SOS, assumes no multiplicity, and is not a spectral-point ansatz. No prior archive record names a split closure of TH(C_7^n). |

## Plan

1. The 2026-12-17 founding whiteboard exhausted five candidate families and left one conditional all-n programme: the theta split-closure hierarchy `t_k(C_7^n)`. If some fixed depth k has `lambda_k = limsup t_k(n)^(1/n) < theta(C_7)`, then `Theta(C_7) < theta(C_7)`.
2. First live test: compute `t_1(C_7^2)`; compare with `theta(C_7)^2 = 11.006915699018139` and `alpha(C_7^2)=10`. A single-vertex split probe gave `11.0069157334592` (within solver tolerance of theta^2, no drop detected). General integer split directions are untested.
3. If split closure is blind, switch to the cheapest frontier test in the new guide: whether Wave 6's local KKT point with `C1<0` lies on the branch that matters for `C1_alln >= 0`.

## Log

### 2026-12-17 — founding whiteboard session

- Wrote 30 directional questions before candidate selection: `QUESTIONS.md`.
- Five independent probes plus an adversarial audit: operator-valued Delsarte, entropy/SDPI/difference entropy, auxiliary gadgets, theta stability/rank, and wildcard mechanisms.
- Proved a state-reduction no-go for the whole operator-system two-point Delsarte class; identified block-PSD as the exact blow-up d*theta(G).
- Hardened multiple negative results: graph entropy collapses to chi_f=7/3<3; theta-corner entropy must use TH(C7bar); the exact C7^2 10-code falsifies the natural difference-entropy bound; finite alpha values cannot be divided to bound Theta; theta stability / rank / cubic irrationality has no linear-in-n rate.
- Found a numerical rank-8 theta-optimal matrix for C7^2 (below the prior rank-9 umbrella).
- Promoted exactly one all-n candidate: the theta split-closure hierarchy.
- Whiteboard at `WHITEBOARD.md`; errata at `ERRATA.md`; seat reports in `seats/`; reruns in `checks/`.

### 2026-12-18 — repository cleanup and migration

- Claude reorganized the repository to `research/NN_<phase>/<campaign>/` at commit c038e30 and created `08_open_exploration/`.
- Registered this folder through `python3 -B scripts/research_index.py --new 08_open_exploration founding_lab ...`.
- Restored the 2026-12-17 artifacts from the lead backup, translated restored path mentions through `research/MIGRATION_2026-12-17.json`, and wrote this schema-compliant README.
- No mathematical result changed during migration.

### 2026-12-18 — after onboarding: exact C1 at p*

- Evaluated C1 at the exact W6_B3 lowest-m point p* (support 87): `C1(p*) = 0.3959177195645597 > 0` and `Theta(p*) = 0.27638848516935355`, using exact rational arithmetic (`checks/c1_at_pstar.py`, `ADDENDUM_C1_AT_PSTAR.md`).
- The known C1<0 local KKT point has a higher objective (`m=0.02873621562958997`) than p* (`m=0.028437990688425785`), so it is not in `Argmin m_3(3/5)`. The current lowest-m point does not refute `C1_alln`.
- Independent confirmation (Claude, 2026-12-18): a separate exact implementation with no shared code, `checks/c1_exact_check_independent.py`, reproduces both Wave 6 witnesses (support 62: C1 = −0.0020490398; support 65: C1 = +0.0199338770, Θ = −0.0768085151) to 1e-12 and gives the identical exact C1(p*) rational. It also finds p* to be a strict local minimiser (λ_min(K_T) = 0.00123), so there is no equal-value face around it.
- Next unresolved question: certify whether p* is the actual global minimizer (or find a lower point). No global optimality claim is made.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| Operator-system two-point Delsarte state reduction: every state compression is scalar feasible, so the optimum is scalar Delsarte (theta(C7)^n) | proved (written proof, independently reviewed) | `seats/matrix-delsarte.md` Theorem 1, `WHITEBOARD.md` 2.1 | `seats/adversary.md` 4.1 | C5=sqrt5; G27=9 (tied at theta) |
| Block-PSD theta variant equals d*theta(G) (independent blow-up), no normalized gain | proved (written proof, independently reviewed); numerical match | `seats/matrix-delsarte.md` 4.1; `checks/matrix/` | adversary rerun exit 0 | d=2: 2theta(C5), 2theta(C7), 2theta(C7^2), 18 on G27 |
| Korner graph entropy: exp(max_P H(G,P))=chi_f(G); C7 value 7/3<alpha(C7)=3; not multiplicative | proved (written proof, independently reviewed); exact computations | `seats/entropy.md` 2, `checks/entropy/audit_entropy.py` | rerun exit 0 | C5 gives 5/2 != sqrt5 |
| Difference-entropy bound H(X-Y) <= n log theta fails at n=2: explicit 10-code has H(D)=3.26569225 and H2(D)=3.09224317 > 2 log theta=2.39852378 | computer-assisted (exact arithmetic) | `seats/entropy.md` 5; `checks/entropy/audit_entropy.py` | rerun exit 0 | C5^2 diagonal code has Ruzsa distance 0 |
| Auxiliary-graph division: Theta(C7) <= U/L for U >= Theta(C7 x H), L <= Theta(H); finite alpha cannot be used for U; Lovasz quotient >= theta | proved (written proof, independently reviewed) | `seats/gadgets.md` 1 | adversary accepted; exact alpha rerun exit 0 | alpha(C7 x C5)=7, alpha(C7 x G27)=19; quotients below certified bound |
| W32.3 complement-sacrifice window is nonempty: (2.109916264, sqrt5]; (33/10,70/33) is feasible | proved; exact/numerical check | `seats/gadgets.md` 3; `WHITEBOARD.md` 2.3 | adversary accepted | C7bar=2.109916264, sqrt5=2.236067978 |
| Theta stability: rank-8 optimal matrix for C7^2; R0 identity; correct n=2 bracket margin 0.04070634; Fekete does not give relative gap ->0; cubic norm has 127.59^(-n) rate | proved identities + numerical witness | `seats/theta-stability.md`; `checks/theta-stability/` | adversary rebuilt rank-8 and R0; rerun exit 0 | C5^2 exact 5-code is theta-tight, rank 1, delta=eps=0 |
| Split-closure conditional theorem: if some fixed k has t_k(C7^n) <= (theta-eps)^n for all n>=n0, then Theta(C7) < theta | proved (written proof, independently reviewed); hypothesis OPEN | `WHITEBOARD.md` 4.1; `seats/wildcards.md` 1 | adversary accepted after tail-quantifier correction | n=1 single-vertex split reaches alpha on C5,C7; n=2 probe blind |
| Existence of k or eps with lambda_k < theta | conjecture | no value of t_1(C7^2) or any general split direction has been computed | not applicable | unknown |
| At the exact W6_B3 lowest-m point p* (n=3, s=3/5): C1(p*)=0.3959177195645597 > 0 and Theta(p*)=0.27638848516935355; the known C1<0 local KKT point has m=0.02873621562958997 > m(p*)=0.028437990688425785, so it is not in Argmin m_3(3/5) | computer-assisted (exact arithmetic) | `checks/c1_at_pstar.py`; `ADDENDUM_C1_AT_PSTAR.md` | independent exact reimplementation `checks/c1_exact_check_independent.py` (no shared code) gives the identical rational and reproduces both Wave 6 witnesses | n=3,s=3/5 only; no global optimality claim |
| External Dec-16 2026 Zenodo certificate: 700-coordinate code with M^(1/700) >= 3.258840854198368... | external computer-assisted record replayed, not a lab result | `checks/external_record/README.md`; 3 upstream checkers exit 0 | lead reran verify.py/check.py/bounds.py | if admitted raises lower endpoint by 9.9452259761e-8; upper unchanged |

Status vocabulary follows `CONTRIBUTING.md`. The 2026-12-17 campaign made no corridor movement; the external lower record is listed separately and is not claimed as a discovery of this lab.

## Closing summary

The session is an audit plus one no-go theorem, not a discovery: no new nonstandard object survived, the corridor is unchanged, and the only promoted all-n direction is the theta split-closure hierarchy. The post-onboarding C1 diagnostic found that the exact lowest-m p* point has C1>0 and that the known C1<0 point is not in Argmin at (n=3,s=3/5). The immediate next step is therefore to determine whether p* is globally minimizing (certify a matching global lower bound or find a lower point), or to test our own W-1 candidate at t_1(C_7^2).


## 2026-12-18 follow-up — W-1 first check

`../2026-12-18_split-closure/` computes the variable-split closure of TH(C7^2): `VSC(C7^2)=10.936722 < theta^2=11.006916` and `> alpha=10`. So the first split level strictly reduces theta at n=2. It gives no all-n bound: VSC is not submultiplicative (VSC(C5)=2, VSC(C5^2)=5), and sqrt(10.936722) is not a capacity bound.
