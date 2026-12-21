# c7-v-w4 — Pod V independent adversarial audit of Pod L & Pod E

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-51`
Window: 2026-12-21 12:36–12:55 EST. **Write scope:** this directory only.

## Deliverables

| file | contents |
|---|---|
| [submission.json](submission.json) | 21 audited candidates (`L-01..L-13`, `E-01..E-08`): pod, files, quoted claim, laws checked, exact checks/outcomes, verdict, proof gaps, prior-art note |
| [submission.md](submission.md) | human-readable audit report, errata, prior-art map, reproduction commands |
| `scripts/AUDIT_RUBRIC.md` | audit rubric prepared **before** pods wrote content (L0–L6 lower bound; E0–E8 entropy/optimization) |
| `scripts/auditlib.py` | standalone helpers: 90-digit `theta(C7)`, exact rational/integer root brackets, cycles/strong powers, G27 SRG constructor, HiGHS exact `alpha`, graph product |
| `scripts/check_witness.py` | exact zero-conflict witness verifier for `C7^d` (split index + independent pairwise; JSON/text) |
| `scripts/check_calibration.py` | independent calibration constants (theta closed form/SDP, small `alpha`) |
| `scripts/check_entropy_laws.py` | reusable law-probe harness for Pod E upper-bound functionals (N1–N7: normalization, domination, monotonicity, submultiplicativity, C5/G27/C7 calibration); self-test with `theta_sdp` (valid), `alpha_milp` (refuted), vertex count (trivial valid) |
| `scripts/verify_pod_e_constants.py` | exact independent re-derivation: `m_1(3/5)=31/101` over all 127 supports; theta identities; weighted-C5 integers |
| `scripts/verify_linear_n5.py` | independent check of Pod L w2: `D_7(2)=5` dissociated witness, 343-word linear code zero conflicts (58,653 pairs), `D_7` theta/counting bounds |
| `scripts/check_dissociated.py`, `scripts/dissoc_fast.py` | dissociated-set search (prior-art linear route) |
| `scripts/build_submission.py` | regenerates `submission.json` from the audit content |
| `outputs/` | captured stdout of all independent checks and the parsed witness JSONs used |

Pinned interpreter for every script:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline result

**Neither pod proves `Theta(C7)=theta` or `Theta(C7)<theta`; corridor unchanged**
(`3.2588407547461085 < Theta(C7) <= 3.3176672073940954`).

Pod L: valid honest conditional framework + valid elementary fragments, with
fixable errata and one real transfer-law error. Pod E: exact calibration + a
valid conditional affine reformulation of mixed-LM (no strict-gap lever) +
unproved finite-level entropy-floor candidates; no all-n theorem.

### Most important findings for the lead
1. **Pod L w2 (dissociated/linear F7 codes) is a prior-art duplicate** of the
   2026-12-16 Step-19 linear thread (`L1_linear_state.md`, `WORKING_STATE_HISTORY.md`
   lines 290–295): same `D_±=floor(5r/2)+1` exact values r=1,2,3,4,6,8, same theta
   bound `2.60619r`, same Conjecture L, same first open `[13,8]_7`. Reaching theta
   needs density `delta >= 1/(1-log_7 theta)=2.606193906`; proved construction is
   `2.5`. (Lead relay's `2.60655` is a slip.) No Θ improvement: `7^{3/5}=3.2141`.
2. **Pod L Def 1.5 weighted-theta screen is malformed as written**: missing
   `0<=x_a<=1`; `TH(H)` is a cone and `theta_w=+infinity`. Fixable; not used in
   proofs.
3. **Pod L Lemma 3.4 has a false inequality** `floor(theta^d) <= theta^d - 1`
   (d=1: `3 > 2.317`). Correct: `< theta^d`.
4. **Pod L L\* "equivalence" is wrong**: the sequence-at-widths-`m_k` form is
   tautological (`=Theta=theta`); fixed-`m` existence is strictly stronger.
5. **Pod L w3 equality corollaries (a),(c) have exponent errors**: `delta_n->0`
   does not give `(theta/beta)^n delta_n->0`; converse needs
   `phi_n=o((theta/7)^n)`, not `(theta/alpha)^n`; (c)'s lower-bound decay
   threshold should be `(theta/beta)^n`. Identities/bounds themselves are valid.
6. **Pod L w5 transfer law 1 is false**: non-induced subgraph direction
   (`H⊆G => Theta(H)<=Theta(G)`) fails (edgeless-2 is a non-induced subgraph of
   `K2`: `Theta=2>1`); only induced subgraphs work. Also "`f` monotone decreasing
   under homomorphisms" is false (`K2->C5`, `f(K2)=1<sqrt5=f(C5)`). Quotient law,
   105/362 witnesses, averaging bound are valid. "Max translation-invariant code
   in C7^4 =105" needs "nontrivial H" (H=0 allows 108).
7. **Pod L w1 actual-layout ceiling is conditional**: row-budget arithmetic is
   valid and verified, but the top-level mixed-token rates need absent ancillary
   tables. Ordinary DP bound 3.261377 and ceilings 3.305/3.308 are correct as
   far as stated.
8. **Pod E mixed-LM envelope yields no strict bound**: supermultiplicativity and
   concavity of `f(θ)=log Theta_mix(θ)` are valid; the ray-limit equality needs
   monotonicity of `k->Psi_{d,k}`; the strict branch only becomes conditional
   affine identity `Theta_mix=θ^{1-θ}Theta^θ` under unproved discrete convexity
   (finite `d=2,3,4` numerics only). It is a reformulation, not progress on
   `<theta`.
9. **Pod E entropy candidates are unproved**: `TRMI(beta)` (w1) verified only
   n=1 interval + n=2,3 points; n=3 ratio for β=1/7 exceeds by only 0.00243 and
   decreases. `EOH` (w4) c=9/20 passes finite global points by 0.00216 but
   **fails at non-global local KKT points S62/S65** (0.3405/0.3584<0.45); only
   global-minimizer version is live. Conditional EOH Theta bound 3.31658<theta.
10. **Exact constants independently confirmed**: `m_1(3/5)=31/101`
    (support {0,1,2,3,5}, p=(25,10,10,25,0,31,0)/101); weighted C5 α_w=367,
    α_w²=134753; theta 90d; floors; α(C5)=2, C5²=5, C5³=10, C7=3, C7²=10,
    G27=6 (prompt's "7" typo), theta(G27)=9. Exact zero-conflict checks pass
    for C7² 10-word (0/45), C7³ 33-word (0/528), C7⁴ 105-word (0 conflicts),
    C7⁵ 362-word (0 conflicts). All rates below theta/certified lower.

## Timing / coverage note
Both pod dirs were empty at 12:36. Polling ran continuously through 12:55;
Pod L root docs were updated again at 12:52–12:53 (worker-summary §6 added;
a/b context typo fixed) and the audit reflects content through 12:54. Pod E
never wrote root `OBJECT/CALIBRATION/BLOCKER/LEDGER` in the window; its lead
member `members/c7-pod-e/README.md` + `submission.json`, w4/w5 READMEs, and
w1 outputs were audited, and w2 was still scripts-only (no report). `c7-e-w1` README (813 lines, status **candidate**) appeared at ~12:55 and was
checked: TRMI(1/8) is honestly labelled with one missing all-n lemma, unscaled
form refuted, fails outside window; no Theta bound claimed. `w3` member
files for Pod E did not appear in the window. Anything written after 12:55 was
not audited.

## Verdict summary
See `submission.md` §2 table. Key verdicts: Pod L framework Lemmas 1.3/2.1/2.2
**valid fragments**; Def 1.5 **unsupported as written**; L\* **open**; w5
subgraph law **refuted**; Pod E mixed-LM **valid fragment, conditional, no
strict bound**; TRMI/EOH **conditional/unproved**; convex-corner obstructions
**valid for tested families**, hom-monotonicity sentence **refuted**.
