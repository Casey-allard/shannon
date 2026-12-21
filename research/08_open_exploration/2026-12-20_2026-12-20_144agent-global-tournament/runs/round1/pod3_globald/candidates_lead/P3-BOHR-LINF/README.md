# P3-BOHR-LINF — Species-1 finite-level candidate

**Status: numerical / finite-level only. Passing the gate is NOT an upper bound and is NOT a proof.**

- `candidate_id`: `P3-BOHR-LINF`
- `metric_name`: `bohr_linf_bias_margin`, `direction`: `higher_is_better`
- `source`: `{pod: "pod3_globald", agent: "p3-w04"}`
- Closest closed buckets: `[17, 18, 3]` (codim-1 Bohr SDP / multi-mode Bohr dichotomy / Hilbert-PSD relaxation).

## Definition

For a staged independent-set record code `I` in `C_7^{\boxtimes d}` of size `M = |I|`, let
`x = 1_I` be the 0/1 indicator on all `7^d` vertices and let

```
xhat(chi) = sum_{v in I} exp(-2*pi*i * (chi . v) / 7),   chi in Z_7^d
```

be the unnormalised DFT over **all** `7^d` characters (numpy `fftn` convention). The
global non-principal Fourier L-infinity bias is

```
B_d(I) = max_{chi != 0} |xhat(chi)| / M      (dimensionless, in [0, 1]).
```

The reported margin is `m_d = min_{I in staged records at d} B_d(I)` with the records
`d=4: M=108`, `d=5: M=367`, `d=6: M=1109`, `d=7: M=3670` and `M=3686`. Higher is
better as a Bohr-structuredness diagnostic. Every record is checked to have exactly
0 adjacent pairs via the FFT autocorrelation over `e in {0,+1,-1}^d` and Parseval
`sum_chi |xhat(chi)|^2 = 7^d M` is checked.

## Values (exact captured output)

| d | codes | m_d | (3/7)^d | m_d / (3/7)^d |
|---|---|---|---|---|
| 4 | M=108 | 0.6846130347527161 | 0.033735943356934604 | 20.2933 |
| 5 | M=367 | 0.6740633834483571 | 0.014458261438686257 | 46.6213 |
| 6 | M=1109 | 0.6791843032152293 | 0.0061963977594369675 | 109.6095 |
| 7 | M=3670, M=3686 | 0.6924822313683227 | 0.0026555990397587 | 260.7631 |

Per code: M=108 -> 0.6846130347527161; M=367 -> 0.6740633834483571;
M=1109 -> 0.6791843032152293; M=3670 -> 0.7405813207414514;
M=3686 -> 0.6924822313683227 (so d=7 minimum is the M=3686 code).

## Files and how to run

- `manifest.json` — Species-1 manifest (`script: "evaluate.py"`).
- `evaluate.py` — standalone evaluator; locates repo root by walking up to `lakefile.toml`, loads the five staged seeds, verifies independence via FFT autocorrelation, prints only one JSON object.
- `output.json` — exact captured evaluator stdout.
- `gate_result.json` — frozen gate output (`passed: true`, 0 failed checks, runtime ~2.29 s).

```
cd runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B lib/gate_harness.py candidates_lead/P3-BOHR-LINF
```

## Finite-only / non-proof statement

The values are measured invariants of five fixed finite-level record codes. They do
not constitute an inequality valid for all independent sets or all `d`; no all-d
theorem is proved, no `Theta(C_7)` upper bound is established, and the certified
corridor is unchanged. Passing the 60-second gate only makes the candidate eligible
for adversarial verification. See `workers_lead/p3-w04/README.md` for the fuller
prior-art and falsifier record.
