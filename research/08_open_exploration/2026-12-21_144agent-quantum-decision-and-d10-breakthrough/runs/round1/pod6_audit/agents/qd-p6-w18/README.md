# qd-p6-w18 — Exact integer-threshold audit (Pod 6, Round 1)

**Status: VERIFIED.** Independent stdlib-only audit of the minimal integer
thresholds needed to beat the certified lower bound
`b = 3.2588407547461085`, plus the TARGETS.md root values and threshold
corrections. **95/95 exact/rational assertions passed; exit code 0; empty
stderr.**

## Deliverables

| File | Description |
| :--- | :--- |
| `audit_thresholds.py` | Rigorous script using only Python stdlib (`Fraction`, big integers, `decimal` for display). |
| `output.txt` | Captured stdout of the pinned-interpreter run (`exit=0`, empty stderr). |
| `submission.json` | Machine-readable results and hashes. |
| `README.md` | This report. |

## Reproduce

```sh
cd runs/round1/pod6_audit/agents/qd-p6-w18
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_thresholds.py
```

No packages beyond the stdlib are imported. No git, no installs, no writes
outside this directory; no `__pycache__`/`.pyc` are produced (`-B`).

## Exact method

Write the baseline decimal exactly as a rational:

`b = 3.2588407547461085 = 6517681509492217 / 2000000000000000 = p/q`.

For any integer `M` and `d >= 1`, **exactly**:

- `M > b^d  <=>  M*q^d - p^d > 0` (big-integer comparison),
- `M < b^d  <=>  M*q^d - p^d < 0`,
- `M^(1/d) > b  <=>  M > b^d`.

Hence the least integer `M` with `M > b^d` is `floor(p^d/q^d) + 1`, and the
script checks both brackets `(M-1)*q^d < p^d < M*q^d` directly with big
integers (`p^d % q^d != 0` also checked for every `d`). No float is used in
any decision. The text of `TARGETS.md` is parsed (SHA-256 recorded in the
output) and the listed `M` and 12-decimal roots are checked against exact
arithmetic.

Printed root digits are **exact truncated decimal digits** computed by integer
binary search for `floor(M * 10^(d*s))^(1/d)`; each 50-digit root is verified
by the integer bracket `K^d <= M*10^(50d) < (K+1)^d`, so the truncation error
is `< 10^-50`. The 12-decimal comparison with TARGETS.md uses exact half-up
rounding via one further big-integer power comparison.

## A. Exact least thresholds `M > b^d` (d = 7..12)

| d | `floor(b^d)` | **least M** | `M^(1/d)` (50-digit truncation) | TARGETS.md 12-dp value | matched |
|---:|---:|---:|:---|:---:|:---:|
| 7 | 3,903 | **3,904** | 3.25891347402124545003407262141909897669704693015586 | 3.258913474021 | yes |
| 8 | 12,720 | **12,721** | 3.25885589481464525469439235396323641674653812786580 | 3.258855894815 | yes |
| 9 | 41,454 | **41,455** | 3.25884798272934297676996383438381602606185214505297 | 3.258847982729 | yes |
| 10 | 135,092 | **135,093** | 3.25884184801558543308858222079615826284246949631759 | 3.258841848016 | yes |
| 11 | 440,245 | **440,246** | 3.25884136230674555559514126313132804058358056416194 | 3.258841362307 | yes |
| 12 | 1,434,688 | **1,434,689** | 3.25884081821837697643851109145952683792283847507694 | 3.258840818218 | yes |

Exact `b^d` values (30 decimals shown):

- `b^7  = 3903.390244834677380447275091724619...`
- `b^8  = 12720.527211545637280331776705470722...`
- `b^9  = 41454.172498841795577062414681788266...`
- `b^10 = 135092.546793500971686920048401968215...`
- `b^11 = 440245.097153106686321214002205856981...`
- `b^12 = 1434688.664679704056162725225214984124...`

Every row has exact bracket `(M-1) < b^d < M`, i.e. `(M-1)^(1/d) < b < M^(1/d)`.
All six listed TARGETS.md roots are correctly rounded to the displayed 12
decimal places.

Root excess over baseline `M^(1/d) - b`:

| d | root − baseline |
|---:|:---|
| 7 | `+7.271927513695003407262141909898e-5` |
| 8 | `+1.514006853675469439235396323642e-5` |
| 9 | `+7.227983234476769963834383816026e-6` |
| 10 | `+1.093269476933088582220796158263e-6` |
| 11 | `+6.075606370555951412631313280406e-7` |
| 12 | `+6.347226847643851109145952683792e-8` |

## B. d10 seed M=134705 is below baseline; shortfall in M is exactly 388

- Exact: `134705 * q^10 < p^10` (strict, big-int), so `134705^(1/10) < b`.
- `134705^(1/10) = 3.25790466561505627197796111619660631994728447002118...`
  (truncated at 50 digits; rounded 8 dp = `3.25790467`).
- `root - baseline = -9.360891310522280220388838033937e-4`.
- `b^10 - 134705 = 387.546793500971686920048401968215...`.
- Minimal threshold `135093`, so `135093 - 134705 = 388` exactly. Confirmed.

## C. Threshold correction: 12566^(1/8) and 40948^(1/9) are below baseline

| d | seed M | `M^(1/d)` (50-digit truncation) | 8-dp root | TARGETS.md states | root − baseline | short of minimal M |
|---:|---:|:---|:---:|:---:|:---|---:|
| 8 | 12,566 | 3.25386576005175124615943085890075750885128820209734 | 3.25386576 | 3.25386576 | `-4.974994694357253840569141099242e-3` | 155 (needs 12,721) |
| 9 | 40,948 | 3.25439526528201127774174374229459054503937926756858 | 3.25439527 | 3.25439527 | `-4.445489464097222258256257705409e-3` | 507 (needs 41,455) |

Exact big-int checks: `12566*q^8 < p^8` and `40948*q^9 < p^9`; both are
strictly below the baseline. The brief's 8-decimal root statements
`3.25386576` and `3.25439527` are the correctly rounded 8-dp values. These
are intermediate milestones only, not baseline beats.

## D. Brief's d11=440247 and d12=1434696 do beat baseline (non-minimal)

- `440247 > 440246` (+1 above minimal): root
  `3.258842035244148243497670165743...`, root − baseline
  `+1.280498039743497670165743474921e-6`; exact `440247*q^11 > p^11`.
- `1434696 > 1434689` (+7 above minimal): root
  `3.258842143234618269167513357276...`, root − baseline
  `+1.388488509769167513357276709745e-6`; exact
  `1434696*q^12 > p^12`.

## E. Other listed starting points are below baseline

- d8 `M=12143`: root `3.23996821276699679464...`, root − baseline
  `-1.887254197911170536e-2`, short of 12721 by 578.
- d9 `M=39636`: root `3.24264099427993992906...`, root − baseline
  `-1.619976046616857093e-2`, short of 41455 by 1819.

## Final verified summary

`d7=3904, d8=12721, d9=41455, d10=135093, d11=440246, d12=1434689` — all
confirmed as the exact least integers strictly above `b^d`. The correction
(12566^(1/8), 40948^(1/9) below baseline) and the d10 `M=134705` shortfall
of 388 are confirmed. All 95 exact/rational assertions pass.

## Source and artifact hashes (SHA-256)

- `TARGETS.md`: `2f49f74382121cb8a48e91655078d9edd934d6ed0b9b06bf917b9da87a21c71a`
- `COMMON_BRIEF.md`: `0a319f86018d7e3aecf1a3b4c8a00ca13b06a2151c43dd87eafb98534a6fe424`
- `audit_thresholds.py`: `b037bcc58c2535eb60f40a2477225c4653360bc6dcabca6f2bbd4548c9cc7419`
- `output.txt`: `bca98380fb43e16dc720b35e56ceb90090ac39a04aeaa747dd80b61f75798d83`

Input hashes are the values recorded by the run; if TARGETS.md or
COMMON_BRIEF.md changes, re-running reproduces fresh hashes in `output.txt`.
