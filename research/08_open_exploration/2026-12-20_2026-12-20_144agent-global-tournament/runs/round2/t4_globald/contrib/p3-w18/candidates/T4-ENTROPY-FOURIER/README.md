# T4-ENTROPY-FOURIER — numerical-only candidate (entropy-clique slack)

**Candidate id:** `T4-ENTROPY-FOURIER` · **Species 1** · **Agent:** p3-w18 (pod3_globald)
**Status:** `numerical only` — all-d target inequality **NOT proved**.
**Gate:** `passed: true` (live verifier v7, sha256 `428ac551…`; 21/21 checks; evaluator
exit 0; runtime 0.078 s; `failed_checks: []`). Formal pass is provisional and is **not**
a proof.

## All-d object

For a finite independent set `I ⊆ C₇^{⊠d}`, `M=|I|`, `X` uniform on `I`:

`m_d(I) := log(7/2) − (1/d) log M = (1/d)(log(7^d) − H(X) − d log 2) = δ_d(I) − log 2`

(nats per coordinate; `δ_d(I)=log7−(1/d)logM` is the volume/Shannon entropy deficit).
Margin `M_d = min over corrected-benchmark records at d`. Direction
`higher_is_better`; units nats/coord; metric `entropy_clique_slack_per_coordinate`.

**Proved all-d (elementary, Lemma L1 of `../../theorem_attempt.md`):**
`m_d(I) ≥ 0` for every independent `I`, i.e. `M ≤ (7/2)^d` — the `2^d`-clique bound
`2^d M = Σ_a |I∩(a+{0,1}^d)| ≤ 7^d`, equivalently the clique Parseval identity
`(1/7^d) Σ_χ |x̂(χ)|² W(χ) = 2^d M` with `W(χ)=∏_j(2+2cos(2πχ_j/7)) ≥ 0` and principal
term `(4/7)^d M²`.

**Open target (NOT proved):** a uniform lower bound `m_d(I) > log(7/(2ϑ(C₇))) =
0.053501080915309696` for all `d,I` would give `|I| ≤ ρ^d` with
`ρ=(7/2)e^{−m}<ϑ=3.3176672073940954`, hence `Θ(C₇)<ϑ(C₇)`. The attempt to prove this
via entropy + the exact window identity `Σ_{e∈{0,±1}^d}r(e)=M` failed; the exact gap and
falsifiers are in `../../theorem_attempt.md` (notably the Fourier/clique second-moment
LP optimum rate tends to `7/2`, and the single-coordinate Shearer shortcut is falsified
by the d=5 M=367 record).

## Corrected-benchmark numerical values

| d | codes (M) | margin `M_d` | baseline `(3/7)^d` | beats gate? | above open target 0.053501? |
|---|---|---|---|---|---|
| 4 | 108 | 0.082230161714313 | 0.033735943356935 | yes (advisory) | yes numerically |
| 5 | 367 | 0.071690598884454 | 0.014458261438686 | yes | yes numerically |
| 6 | 1118 | 0.082880192876194 | 0.006196397759437 | yes | yes numerically |
| 7 | 3670, 3686 | 0.079577663033973 | 0.002655599039759 | yes | yes numerically |

Per-code: M108_d4 0.082230161714; M367_d5 0.071690598884; M1118_d6 0.082880192876;
M3670_d7 0.080199119774; M3686_d7 0.079577663034 (min at d7 = M3686).

These are finite-level numerical facts on five records; they do **not** prove a uniform
lower bound and are **not** a `Θ(C₇)` bound. `m_d` is the round-1 `P3-SIZE-ENTROPY`
volume entropy deficit minus `log 2` (same scalar information on records, now on the
corrected d6 `M=1118` benchmark); it is not a new obstruction bound.

## Files

`manifest.json`, standalone stdlib `evaluate.py` (prints only the species1 JSON object),
`output.json` (captured stdout), `gate_result.json` (live verifier result),
`submission.json`, `README.md`.
