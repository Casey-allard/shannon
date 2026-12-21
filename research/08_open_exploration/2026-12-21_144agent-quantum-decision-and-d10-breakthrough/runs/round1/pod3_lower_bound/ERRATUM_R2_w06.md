# ERRATUM to Round-1 Pod-3 report (added in Round 2, 2026-12-21)

Source: worker `qd-p3-w06` Round-2 correction note
(`runs/round2/pod3_d10_push/agents/qd-p3-w06/outputs/CORRECTION_NOTE.md`).
Round-1 files themselves are left untouched.

The Round-1 sentence "w06 proves exact alpha=363 for 363 of the 367 large masks
of the 134705 seed; only 4 size-358 cosets remain open (358<=alpha<=392)" is
**RETRACTED**.  Root cause: HiGHS 1.16.1 with a partial MIP start first solves a
feasibility-completion sub-MIP for the supplied variables and prints an
"Optimal Primal=Dual=-K" report for that fixed-fibre subproblem only.  The
full MIP then started and did not finish within the 45-55 s timeout.  The
reported "-363"/"-358" values therefore only show the current fibre is maximal
inside allowed(c), not that alpha(allowed(c)) equals the fibre size.

Retracted/OPEN claims:
- Round-1 "exact alpha=363 for the 336 masks of size 15867 and 27 masks of size
  15401" (same artifact); the "subset sandwich" for 15401 should be treated as
  not an alpha proof.
- Any "full C7^5 Optimal -367" log line did not prove alpha(C7^5)=367.

Valid results that stand:
- corrected-mask fibre censuses and maximality of 134705 and 134753;
- 32 size-367 isolated cosets of 134753 with allowed(c)=16807;
- small allowed masks (fibres 8/19/26 -> allowed 16/28/43) exact MIS = fibre
  size (independent exact branch-and-bound; lead's no-warm-start HiGHS MILP
  gives the same);
- structural upper bounds for large masks: fibre <= alpha(allowed) <=
  alpha(C7^5) - |S| <= 401 - |S| (e.g. 134705 mask 14566: 358<=alpha<=392;
  PS 14981/14636/14414/14123: 359<=alpha<=393; 12531: 348<=alpha<=386;
  11619: 341<=alpha<=375; full 16807: 367<=alpha<=401);
- no single-coset refill improvement found (heuristics/LNS only).

The Round-1 summary table row "w06 exact alpha=363 ..." must not be cited; use
the bounds above.  Round-2 report (`runs/round2/pod3_d10_push/ROUND2_REPORT.md`)
records this correction.
