# qd-p6-w17 — fresh pinned-verifier seed audit (summary)

- Generated (UTC): `2026-12-21T04:51:11.847+00:00`
- Pinned verifier: `checks/verify_lower_and_quantum.py` v1.1.0, sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`
- Verifier SHA-256 matches documented v1.1.0: **True**
- Verifier `--selftest`: exit 0, 64/64 matched, 1.747894 s

## Seed files (campaign_root/seeds/, SHA-256 of bytes as stored)

| Seed file | Bytes | SHA-256 | Format |
|---|---:|---|---|
| `seeds/d10_M134705.json` | 2964267 | `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b` | JSON witness (run directly) |
| `seeds/d5_M367.txt` | 3670 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` | raw coordinates (wrapped verbatim) |
| `seeds/d6_M1120.json` | 50463 | `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` | JSON witness (run directly) |
| `seeds/d8_M12143.txt` | 194478 | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` | raw coordinates (wrapped verbatim) |

## Fresh pinned-verifier results

| Seed | kind | d | claimed M | verified M | accepted | status | failed checks | beats baseline | exit | duration (s) |
|---|---|---:|---:|---:|---|---|---|---|---:|---:|
| `d10_M134705.json` | discrete_z7 | 10 | 134705 | 134705 | True | verified | none | False | 0 | 16.972735 |
| `d5_M367.txt` | discrete_z7 | 5 | 367 | 367 | True | verified | none | False | 0 | 0.553519 |
| `d6_M1120.json` | discrete_z7 | 6 | 1120 | 1120 | True | verified | none | False | 0 | 0.43201 |
| `d8_M12143.txt` | discrete_z7 | 8 | 12143 | 12143 | True | verified | none | False | 0 | 1.338846 |

## Confirmations

- **d10 M134705**: seed SHA-256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b` (MATCHES expected `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`); verifier-reported SHA-256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`; verified M = **134705**; accepted = **True**; status = **verified**; failed checks = none.
- **d5_M367.txt**: verified d = **5**, verified M = **367**; accepted = **True**; status = **verified**; failed checks = none; beats certified baseline = False (minimal integer M to beat baseline at this d: 368).
- **d6_M1120.json**: verified d = **6**, verified M = **1120**; accepted = **True**; status = **verified**; failed checks = none; beats certified baseline = False (minimal integer M to beat baseline at this d: 1198).
- **d8_M12143.txt**: verified d = **8**, verified M = **12143**; accepted = **True**; status = **verified**; failed checks = none; beats certified baseline = False (minimal integer M to beat baseline at this d: 12721).

## Method notes

- Each witness was verified by a **fresh subprocess** of the pinned verifier (`python3 -B -W error checks/verify_lower_and_quantum.py --witness <path> --json-out <report>`), with `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, and `TMPDIR` inside this agent directory.
- Exact child stdout/stderr bytes are stored under `out/raw/seed_*.stdout` and `out/raw/seed_*.stderr`; per-run commands, timestamps, exit codes and timings are in `out/raw/seed_*.runner.json`; the verifier's `--json-out` reports are `out/<seed>.verify_report.json` and were checked byte-identical to stdout.
- `d5_M367.txt` and `d8_M12143.txt` are raw whitespace-separated coordinate files, not JSON witnesses; they were wrapped verbatim (no coordinate changed or reordered) under `wrappers/`, and the wrappers were verified. `d6_M1120.json` and `d10_M134705.json` are JSON `discrete_z7` witnesses and were passed to the verifier directly from `seeds/`.
- For each witness the pinned verifier ran both independent exact checks: big-int bitmask/grid (`conflict_bigint_bitmask`) and direct bucketed cyclic Chebyshev (`conflict_direct_cyclic`), plus schema, uniqueness, method-agreement and exact rational bound-certificate checks.

