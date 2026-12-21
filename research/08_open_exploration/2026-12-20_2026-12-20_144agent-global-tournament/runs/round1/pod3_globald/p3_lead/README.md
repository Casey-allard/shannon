# `p3_lead` — Independent Audit & Synthesis of Pod 3 (`pod3_globald`)

**Role:** Pod 3 lead synthesis (`is_candidate: false`, `gate_passed: false`, `status: "computer-assisted (exact arithmetic)"`).  
**Scope:** Independent audit of all 23 official workers (`workers_lead/p3-w01..p3-w23`), all 17 official candidates (`candidates_lead/*`), the 5 unquarantined top-level backup dirs (`p3_w18, p3_w20..p3_w23`), `stage12/stage25` vs `stage22` record codes, $C_5$ calibration, an explicit `[5,3]` linear code counterexample in $C_7^{\boxtimes 5}$, and fresh `checks/verify_candidate.py` (`2026-12-20-v7`) reruns.

## Files in this directory
- `script.py` — self-contained audit script (zero imports from `pod3_globald/lib/` or worker code; runtime ~11 s under `-W error`).
- `output.json` — exact captured stdout JSON from `script.py`.
- `gate_reruns/` — 20 fresh `verify_candidate.py` (`2026-12-20-v7`) outputs (17 official + 3 unrostered top-level manifests).
- `submission.json` — structured submission record matching `templates/SUBMISSION_TEMPLATE.json`.
- Pod-level summary written to `../POD3_SUMMARY.md`.

## Key Findings (Exact vs Numerical vs Killed)
- **Proved / exact integer / computer-assisted:**
  - `23/23` official workers complete and schema-clean; `17/17` official candidates rerun under `v7` agree `17/17` with stored `v5` results (`13` pass, `4` fail) and with worker `gate_passed` flags.
  - All 5 `stage12/stage25` codes and all 5 `stage22` codes verified 0-conflict, 0-duplicate independent sets via chunked integer `uint8` arithmetic (`stage22` differs from `stage12/stage25` on 4/5 codes; only `d7_3686` matches).
  - Exact `[5,3]` linear code in $C_7^{\boxtimes 5}$ (`G = [[1,0,0,2,1],[0,1,0,1,5],[0,0,1,3,3]]`, `M=343`, 0 conflicts) has `heavy_b1_rank = 2/5 = 0.40`, refuting any universal `P3-BOHR-RANK = 1.0` claim.
  - Exact triviality proofs: `P3-SIZE-ENTROPY >= log(7/vartheta) = 0.74667755`, `P3-SLAB3 >= 3/7 = 0.42857143` (pigeonhole), `P3-FOURIER-L1L2 >= 1` ($\ell_1 \ge \ell_2$), `P3-CLIQUE-BALANCE = (3/7)^d - 1/M`.
  - Exact `L4` documentation discrepancy: `POD3_DEFINITIONS.md` §2 prints non-principal `Σ_{χ≠0}|x̂|⁴/M⁴`, while `POD_REPORT.md` §6 and `canonical_stats.json` print all-mode `Σ_χ|x̂|⁴/M⁴` (exact difference `1.0`).
- **Numerical:**
  - Zero-shared-code recomputation matches all 17 `candidates_lead/*/output.json` to `<= 2.075e-15`.
  - `C5` calibration (`C5_d1_M2`, `C5_d2_M5`, `C5_d4_keyed_flat_M25`) confirms none of the 13 passing official metrics separates $C_7$ from tight $C_5$.
  - Unrostered `p3_w23` (`P3-W23-EDGE-SHELL-GIBBS-KL`) matches direct all-$7^d$-coord dual evaluation to `<= 1.78e-15` (`0.0475434595, 0.0407116624, 0.0320926652, 0.0239467081` nats; `v7/True`), but assumes irrational $|I|=\vartheta^d$, is positive on $C_5 @ \sqrt{5}$ (`0.015421..0.005916`), has flat minimizing $q^*$ (`max q*/cap = 0.0298 -> 0.0032`), and beats `(3/7)^d` via a $B_{\ge 1}$ $e_1$-mean shift scaling as $\Omega(d(25/49)^d)$ vs $(21/49)^d$.
- **Killed / verdict:**
  - **`0/17`** official candidates are non-trivial certified all-$7^d$-coordinate bounds beating `(3/7)^d` at $d=5,6,7$. **`0`** $\Theta(C_7)$ upper bounds from either official or unrostered Pod 3 outputs.

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_lead/script.py \
  > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_lead/output.json
```
