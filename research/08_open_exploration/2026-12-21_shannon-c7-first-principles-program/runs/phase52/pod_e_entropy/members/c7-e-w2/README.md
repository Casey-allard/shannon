# c7-e-w2 — Phase 52: full 16807 F7^5 shear scan from n15 record to n18 — no improvement

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-224`) |
| Target | independent full16807 F7^5 shear scan extending n15 D141⊕line record to n18; exact rank6/hitting/D-trie/Rphi/R2; verify s=0/baselines; seek below n18 `.859365582298` or n9 `.429682791149` or ≤0 |
| Status | **full scan complete, no improvement** — 16807 effective shears covered exactly via s↔−s symmetry (8404 canonical reps); best Rphi **`.866100712550`** at `s=[0,0,0,0,2]` (D1551), above n18 record `.859365582298`; s=0 product Rphi `.874234634117`; no below-n18/n9 Rphi; no Rphi≤0; no negative R2. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_full_shear_scan.py`, `outputs/01_full_shear_scan.json` |

---

## 0. Construction and s=0 verification

K15 rows from Phase51 w5 (D423, Rphi `.721743971163`, R2 `.422840446770`).
K18 rows `(K15_i | φ_i), i=1..5` plus `(0^15 | L)`, `L=(1,2,3)`,
`V=(1,1,6)`, `w=3^{-1}V=(5,5,2)`, `φ_i=s_i w`, `s∈F7^5` → 16807 effective
shears. Hitting: nonzero second block multiple of L hits; zero second
block reduces to K15 hitting.

D18(s) = X0×{0} ∪ X_s×{−V} ∪ X_{−s}×{V}, where
`X_t={d∈{−1,0,1}^15: K15 d=t}`; D sizes **1209–2463** for s≠0
(D1269 at s=0). For s≠0 each d15 determines d3 uniquely → last3
coordinates conditional C=1 (φ contribution0); exact 15-level DP with
full target including last3 weight `u³`. For **s=0** the product
K15record⊕line has nondegenerate last3 distribution; evaluated by direct
product additivity: D=3·423=**1269**, R2 `.504091657859`,
R_phi **`.874234634117`**, R_J `.430845652691`, R_full `.037125146619`.
(Initial s=0 naive DP value `.2717` was a last3-determinism artifact and is
discarded/corrected in output.)

## 1. Full scan results (16807 shears; s↔−s symmetry exact)

Symmetry s↔−s swaps V↔−V in last3 and X_s↔X_{−s}; identical Rphi/R2/D.
Canonical reps 8404 cover all16807; exact D-trie DP for every rep;
build cube15 grouping 21.5s; scan 89.3s with 6 processes; D range s≠0
**1209–2463**, total ~111s.

| statistic | value | s | D |
| :--- | ---: | :--- | ---: |
| **min R_phi (s≠0)** | **`.866100712550`** | `[0,0,0,0,2]` | 1551 |
| min R2 (s≠0) | **`.459848604921`** | `[2,2,0,0,0]` | 1287 |
| min R_J | `.347253747674` | `[1,5,2,6,2]` | 1927 |
| min R_full | `−.428556525081` | `[2,2,3,6,3]` | 2463 |
| s=0 product | Rphi `.874234634117`, R2 `.504091657859` | `[0,0,0,0,0]` | 1269 |

- Best shear s=`[0,0,0,0,2]`: D1551, **R2 `.513544025631`**, **Rphi
  `.866100712550`**, R_J `.414234249963`, R_full `.000869261739`.
- **No R2≤0, no Rphi≤0** among all16807 (canonical8404 exact + symmetry).
- **No improvement below n18 record `.859365582298`** (best `.866100712550`
  is higher by `.00673513`), and no below n9 `.429682791149`.
- Best shear is slightly lower Rphi than s=0 product `.874234634117`
  (by `.00813392`), but still above n9C1² record.
- All 16807 s included: nonzero canonical reps8403 + s=0; negative R2 not
  found; R_J/R_full can be negative only as known relaxations.

## 2. Coverage / limits

- Full16807 effective shear space scanned exactly (no sampling), via
  proven s↔−s symmetry; 8404 exact D-trie DP evaluations; D1209–2463
  (s≠0); ~111s total (21.5s cube15 grouping +89.3s scan).
- Fixed K15 rows/order, line L=(1,2,3), V=(1,1,6), φ_i=s_i w; no order
  variants or other lines in this scan; no local shear refinement beyond
  full family; no exact algebraic certificate; no all-n proof; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase52/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_full_shear_scan.py
```

| file | content |
| :--- | :--- |
| `scripts/01_full_shear_scan.py` → `outputs/01_full_shear_scan.json` | K15→n18 F7^5 shear construction; cube15 syndrome grouping; full8404 canonical (16807 via symmetry) exact D-trie DP; s=0 product corrected; minima/hist/results |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- **Full16807 shear scan complete:** best Rphi `.866100712550` at
  s=[0,0,0,0,2] D1551, R2 `.513544025631`; s=0 product `.874234634117`/R2
  `.504091657859`, D1269.
- No below n18 `.859365582298`, no below n9 `.429682791149`, no Rphi≤0,
  no negative R2. Negative R_J/R_full only known relaxations.
- Coverage full family (8404 canonical exact); fixed K15/order/line;
  no exact certificate; no unconditional Theta claim; EOH out of scope;
  corridor unchanged.
