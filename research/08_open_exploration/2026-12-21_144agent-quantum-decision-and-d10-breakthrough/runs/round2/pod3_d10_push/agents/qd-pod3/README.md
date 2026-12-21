# qd-pod3 — Pod 3 Round-2 lead, d=10 seat 12/12

Campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`; tree `tree-a7e8c2de89848c9d`;
tasks `qd-pod3`; shared task `task-43` (R2-3 all-24 d=10 push). Write scope:
`runs/round2/pod3_d10_push/` (own dir `agents/qd-pod3/`, pod-root ROUND2 artefacts).
Pinned env: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No git, no installs, no new agents (same 24 roster; all 24 on d=10).

## Status

`completed_negative_no_new_record`. Round-2 target was **M>=135093 at d=10** (+340 over valid best
134753). No new valid witness above **M=134753** was found in Pod 3 Round 2; no baseline-beating
witness exists. Valid best d10 remains M=134753 (canonical PS Gao product 367^2+8^2, recovery/equal
of prior BPZ record, NOT a new world record; 340 short) and seed M=134705. d9 39652, d11 411232,
d12 1352762 stay intermediates only.

## Lead-seat exact results (all negative; exact integers)

### 1. The 32 size-367 cosets of M=134753 are isolated; dropping one frees nothing
`isolated_replace.py` → `isolated_children.json`; `isolated_refill.py` → `isolated_refill_greedy.json`.

- Separable cyclic box count of used first-layer cosets: exactly **32** used cosets have
  `cnt[used]==1` (only themselves in their closed L∞ neighbourhood) — these are the 32 size-367
  cosets (allowed(c)=16807, independently re-derived). They are pairwise non-confusable and
  non-confusable with all other used cosets.
- For a dropped isolated coset c, every unused `d in N(c)\{c}` has **allowed_d = 0** after removing
  c's fibre: the other `len(others) ∈ [4..20+]` used neighbours of d already cover all 16807
  second-layer words. `isolated_refill_greedy.json`: 32×242 = 7744 (c,d) pairs, all allowed 0;
  no `cnt[d]==1` unused coset adjacent to an isolated c (no 1→2 replacement possible).
- Consequence: replacing an isolated 367-coset can only help by putting a **larger d5 independent
  set inside its own fibre** (need alpha(C7^5)≥378 for +340, since 32·(α−367)≥340).

### 2. Exact single-coset refill alpha for all small-fibre cosets of M=134753
`small_mask_exact.py` → `small_mask_exact_summary.json`.

343 small-fibre cosets grouped into 5 allowed-mask classes (exact α by HiGHS MILP, optimal):

| fibre size | #cosets | allowed size | exact α | gain |
|---:|---:|---:|---:|---:|
| 8 | 290 | 16 | 8 | 0 |
| 8 | 26 | 8 | 8 | 0 |
| 8 | 19 | 8 | 8 | 0 |
| 19 | 3 | 28 | 19 | 0 |
| 26 | 5 | 43 | 26 | 0 |

Total independent-refill gain = **0** for all small-fibre cosets.

### 3. FFT translate/sign-flip fit test against large allowed masks of M=134753
`fft_fit.py` → `fft_fit_summary.json`, `fft_fit.stdout`.

- Large-fibre cosets (size≥300: 5×341, 3×348, 327×359, 32×367) have only **7 distinct allowed
  masks** and 4 distinct uniform fibre codes.
- Using exact length-7 DFT correlations, tested every translate (16807) and all 32 sign-flipped
  translates of the 367-fibre code and the seed d5 367-code (2 codes × 32 signs × 7 masks = 448
  combinations, ~1M placements): the only zero-correlation (fitting) placements occur for the
  32 isolated masks where allowed=16807 (trivial); **no translate/sign-flip of either 367-code
  fits any 359/348/341 allowed mask**.
- Missing still: exact α for the large 359/348/341 allowed masks and any non-translate
  independent set there (worker w06/w19 tasks).

### 4. Aggregation
`aggregate_round2.py` scans all 24 round-2 dirs and writes
`../../ROUND2_ROSTER.json` (= `../../ROSTER.json`), `../../ROUND2_REPORT.json`,
`../../ROUND2_REPORT.md` (headcount 24; 24/24 submission.json + README at wrap-up; witness
catalogue with exact baseline flags; best-by-dimension; retraction/invalid notes).

## Commands (from this directory)
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error isolated_replace.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error isolated_refill.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error small_mask_exact.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error fft_fit.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error aggregate_round2.py
```

## Files
`isolated_replace.py`, `isolated_children.json`, `isolated_refill.py`, `isolated_refill_greedy.json`,
`isolated_refill.stdout`, `small_mask_exact.py`, `small_mask_exact_summary.json`,
`small_mask_exact.stdout`, `fft_fit.py`, `fft_fit_summary.json`, `fft_fit.stdout`,
`aggregate_round2.py`, `submission.json`; pod-root `ROUND2_ROSTER.json`, `ROSTER.json`,
`ROUND2_REPORT.md`, `ROUND2_REPORT.json`.
