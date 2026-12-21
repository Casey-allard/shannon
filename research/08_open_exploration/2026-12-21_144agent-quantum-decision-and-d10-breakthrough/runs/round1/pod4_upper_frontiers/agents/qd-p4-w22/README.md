# qd-p4-w22 — Pod-4 prior-art & screening ledger

**Worker:** `qd-p4-w22` (Pod 4 upper frontiers, round 1, isolated)
**Assignment:** prior-art & screening ledger for Pod 4. Read the full Buckets 1–37 obstruction map,
screen every Pod-4 mechanism against it, and provenance-audit `exp168`–`exp173`.
**Status:** complete. Read-only synthesis; **no new numerical claims, no new theta bound, no corridor move**.

## Deliverables in this directory

| File | Contents |
|---|---|
| `SCREENING_LEDGER.json` | machine-readable ledger: 15 mechanism rows (`mechanisms[]`), closed Buckets, closed exps, citations, key numbers, expected outcome, calibration, provenance, limitations |
| `SCREENING_LEDGER.md` | prose + table version of the same ledger |
| `submission.json` | required worker submission: agent, assignment, mechanism, `closed_buckets_screened[]`, `assumption_broken`, honest verdict, `key_numbers`, `calibration`, `evidence_files`, `limitations` |
| `README.md` | this file |
| `scripts/archive_query.py` | read-only (`immutable=1` URI) FTS/LIKE query helper over `memory/ARCHIVE_INDEX.sqlite`; usable replacement for `scripts/archive_search.py`, which hardcodes `/home/callard/shannon` and writes a lock |
| `scripts/screening_search.py` | 87 labeled FTS queries + 15 LIKE scans + experiment-number scan (writes `captured/screening_search.json/.txt`) |
| `scripts/screening_search2.py` | 60 further targeted FTS queries + 10 LIKE scans for C7^3 Lasserre/Schrijver, subrank/slice-rank, exp129/130/133 and theta′ (writes `captured/screening_search2.json/.txt`) |
| `scripts/build_ledger.py` | rebuilds `SCREENING_LEDGER.json/md`, `submission.json`, `README.md`; validates every cited path exists |
| `captured/screening_search.json/.txt` | first search batch raw results (incl. `exp_scan`: numbers found 79–133, max 133) |
| `captured/screening_search2.json/.txt` | second search batch raw results |

## Reproduce

```bash
cd <repo root>/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w22
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/archive_query.py '"fractional Haemers"' --limit 5 --json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/screening_search.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/screening_search2.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_ledger.py
```

`archive_search.py` was **not** used: it hardcodes `/home/callard/shannon` and attempts a lock write.
The existing archive index was queried directly in read-only `immutable=1` mode instead. No git, no installs,
no protected-path writes; the only writes are in this agent directory.

## Verdict (one screen)

**Killed by explicit prior theorems (Buckets 1–37):**

- **P4-01 Fractional Haemers over F_p, p∈{2,3,5,7,11}, blowup k≥3** — Buckets 2/16/28. Thm A21.1:
  `minrk_F(C_{2m+1}[Kbar_k]) = ceil((2m+1)k/2)` for all fields and all k≥1, so `H_f^F(C7)=7/2` over every field.
  Thm A22.1: `H_f^F(C7^2) ≥ 797/72 = 11.069444 > θ² = 11.006916`; lifts to `≥ 797/24 = 33.208333` on C7³.
  One-shot ranks: `minrk_F(C7²) ≥ 12` (`≥13` over F2); `minrk_{F2,F3,F5,F7}(C7³) ≥ 37`.
- **P4-02/P4-03 CVZ / Strassen quantum functionals & support functionals on C7 and C7^⊠2** — Buckets 2/3/8/14/24/30/31.
  Thm 9 (gen1): for every T-fitting s-tensor (all s,b,r,F): `H_f ≤ sr~/b ≤ ρ^θ/b` and `F_θ ≥ H_f = 3.5`.
  Thm W2-12(c) (gen23): on all G3-closed supports, `ζ^θ ≥ F_θ ≥ rk_G ≥ sr~ ≥ gr~ ≥ 3.5` for every θ.
  Cycle 7 numerics: clique-cover CVZ(C7)=4.0, symmetric ≥7.0, DFT-zeroed ≥5.03376. Family 379 fitting
  tensors closed (Thm 11/R-F379/W5.1).
- **P4-04 Vrana E_α^QR / convex-corner interpolations** — Thm B23.2: `E_α^QR(G) ≥ θ(G)` for all α;
  vertex-transitive corners collapse to the geometric mean; TH↔Haemers(0.5)=3.4076 > θ;
  TH↔VP(0.5)=3.1548 < θ but fails G1/G3 (non-submultiplicative). Buckets 24/36.
- **P4-06 Schrijver θ′ on C7^⊠3** — Buckets 10/24/27. `θ′ = θ` on C7 and C7²; θ′ is supermultiplicative
  (`θ′(G⊠H) ≥ θ′(G)θ′(H)`, gen7 Thm S22); with θ′ ≤ θ (Lovász multiplicative) this gives
  `θ′(C7^⊠3) = θ(C7)^3 = 36.5172832692` **exactly**. A D7 wr S3 SDP can only reproduce it.
  Finite-d 2-vertex-conditioned θ′ = 36.077424 (not full θ′); Schrijver union-SDP subset values 33.92–35.78
  cannot lift (7^{Θ(n²)} covering entropy).
- **P4-07 Fixed-level higher-order Lasserre/Terwilliger on C7^⊠3 (D7 wr S3, 343 v)** — Bucket 27 + Stage 41.
  Asymptotic fixed-level kill `lim_d ϑ_k^{1/d} = θ` (ratios 0.9043→1.0000). Finite-d values: Las₂⁺(C7³) ∈
  [33.90314580, 35.08033846] (earlier [33.9687,34.0290]); sparse Las₃⁺ ≤ 34.194152 (K=167; full K=15,444 unsolved);
  S₃-coupled 3-pt Lasserre-2 = 35.128204; Terwilliger ϑ₃(C7³) = 35.127881; VSC(C7³) = 36.512219 (SCS only).
  All below θ³ = 36.517283 but finite-d only. `Las_2^+` supermultiplicative; A41-4: `L_∞^+ ≥ 3.2721 > C23`.
  Fixed-level-2 Lasserre quantitatively retired; only growing-degree `deg = c n` survives.
- **P4-08 Lovász–Schrijver N_+ hierarchy** — Thm S37(e) permanent all-n closure `N_+(C7^⊠n)=θ^n`;
  Thm S48 sublinear-round closure.
- **P4-10 T-fitting tensor ranks (slice/partition/geometric/analytic/flattening)** — Buckets 2/8/14/30/31.
  Diagonal slice embeds a Haemers matrix in every flattening → rank ≥ minrk_F(C7)=4 per copy and ≥ H_f
  asymptotically; Thm 9/10, W2-12, Stage 34 T2.2, Stage 41 all-s closure; analytic rank fails G3.
- **P4-15 CLP / polynomial method** — exp100 (`D≤9` infeasible, `D=10` feasible, Γ₇(10/3)=7.0; Γ₇(2)=6.156),
  gen13 Thm G37, stage36 Thm S43, cycle25 Thm A25.1b (`D≥4n`).
- **P4-13 tested non-polystable border degenerations** — A29.1/F09: killed/theta-tight; C5=5, C7=7 calibrations.
- **P4-12 'asymmetric subrank' / single-copy CLP lifts** — single-copy CLP slice rank is on the explicit kill list;
  the exact phrase 'asymmetric subrank' has **0 archive hits**. Open only as a not-yet-defined multi-copy
  non-fitting object.

**Genuinely open residual (no prior theorem excludes them; NO concrete candidate/computation in record):**

1. **P4-05** a new non-complement-symmetric asymptotic-spectrum point Φ ∈ Δ(G) in the W32.3 window
   (`Φ(C7)<θ`, `Φ(C7bar)∈(2.109916,√5]`, `Φ(C5)=√5`); Stage 41 lists this as one of only three surviving shapes.
2. **P4-09** a genuinely growing-degree (`deg = c n`) non-univariate multivariate SOS / Boolean non-submodular
   inequality with a proved all-n rate below θ (Stage 41 §3: must break fixed-level assumption).
3. **P4-11** genuinely sub-partition-rank tensor invariants `Q~ < pr~` on non-tight/non-fitting fitting tensors
   (W1-TENSOR-03 border-subrank defect functional is CONJECTURE; Stage 41 surviving shape (b); Stage 30 §5.1).

**P4-14 exp168–exp173 provenance: ABSENT from this checkout.** They occur only in `COMMON_BRIEF.md` L117/L127 and
`TARGETS.md` L55. The archive index snapshot (7,318 files / 140,719 chunks; 2026-12-20 17:52) has **0** chunks
matching `%exp168%`…`%exp173%` and `%exp134%`…`%exp142%`; experiment numbers present are **79–133 (max 133)**.
`MASTER_OBSTRUCTION_MAP` L5/L47 covers `exp79–exp133`; bucket 28 is `exp131–exp133`. The prior campaign's
`lq-p1-w23` already found exp143/144 dangling with the same exp133 cutoff. No Pod-4 mechanism is closed on the
basis of exp168–173; they cannot be screened from this checkout.

## Notes / limitations

- Archive index snapshot predates this campaign; absence of hits is not proof of absence of prior art.
- All numerical values are cited from prior records; none was re-solved here. Several are marked numerical/SCS-only
  or conditional in their source (e.g. A41-4 conditional on A41-1; VSC(C7³) SCS only; Stage 41 all-s partition rank).
- Round-1 isolation respected: no other Pod-1..5 Round-1 outputs read.
- `build_ledger.py` validates that every cited file exists relative to the repo root and fails if not.
