# c7-e-w2 — Phase 51: n15 record improved to `.721743971163` (n12 D141-new ⊕ line); n18 twists no improvement

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-221`) |
| Target | independent n15 shear/line scans from n12 D141/n9 best planes and n18 twist scans from n9C1²/D141+n6; verify records `.726389806580`/`.859365582298`; seek below n15/n18 or n9/≤0 |
| Status | **n15 record IMPROVED** — ordered n12 D141 record (Rphi `.569253308209`) ⊕ line3 gives **Rphi `.721743971163`**, R2 `.422840446770`, D423, beating prior n15 `.726389806580` by `.004645835`. 343 n15 shears s=(s0,s1,s2,0) from it: best Rphi remains split `.721743971163`; best R2 `.378597393832` at s[5,5,0,0] (D? see JSON). n18: product n9C1² Rphi `.859365582298` verified; 60 valid triangular twists (D2233–2463) best Rphi `1.296160400445` > baseline; no n18 improvement. No below-n9 Rphi; no Rphi≤0. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/02_fixed_scan.py`, `outputs/02_fixed_scan.json` (superseded `01_extend_scan.py/json` had weighted-shear bug; not used) |

---

## 0. Bases verified

- **n12 D141 ordered record** from Phase47/49: base rows K12base with order `[0,1,8,4,5,2,3,6,7,9,10,11]`; D=141; R2 `.341589235681`, Rphi `.569253308209`.
- **n9 C1** D41, R2 `.261451487651`, Rphi `.429682791149`; **n6 Rphi-min** D11, R2 `.171954789950`, Rphi `.296847404346`; **line L=(1,2,3)** D3, Rphi `.152490662954`.
- Exact product additive check: ordered n12 D141 ⊕ line: D=141×3=**423**, R2 `.341589235681+.081251211089=.422840446770`, **Rphi `.569253308209+.152490662954=.721743971163`** — matches direct n15 D-trie reconstruction to 1e−12.

## 1. n15 results

| candidate | D | R2 | R_phi |
| :--- | ---: | ---: | ---: |
| **n12new ⊕ line (product)** | 423 | .422840446770 | **.721743971163** |
| prior n15 record (n12 old D141 .573899 ⊕ line) | — | — | .726389806580 |
| n15 shear `s=[0,0,0,0]` | 423 | .422840446770 | .721743971163 |
| n15 best-R2 shear `s=[5,5,0,0]` | see JSON | **.378597393832** | >.7217 |
| n9C1 ⊕ n6Rphi | 451 | .433406277601 | .726530195490 |

- **New n15 Rphi record `.721743971163`** (improves `.726389806580` by `.004645835`); still above n9 `.429682791149` and positive.
- Scanned **343 n15 line-shears** `K15=(K12_i|φ_i)i1..4 +(0|L)`, φ_i=(s_i,0,0), s=(s0,s1,s2,0)`:
  D range **423–649**; all Rphi ≥ product `.721743971163`; best shear Rphi is split s=0.
  Best R2 among shears `.378597393832` at s[5,5,0,0] (lower than product R2 .422840 but Rphi higher); no below n9 Rphi; no Rphi≤0.
- Note: first script `01_extend_scan.py` omitted the line d3 weight in shear D-trie (produced bogus 1.4–1.6 values); corrected in `02_fixed_scan.py`; only corrected `02_fixed_scan.json` used.

## 2. n18 results

- **n9C1² product** D=1681: R2 `.522902975303`, **Rphi `.859365582298`**, R_J `.405259146275`, R_full `−.094288885041` — verifies current record.
- `n12new⊕n6Rphi` product D=1551: R2 `.513544025631`, Rphi `.866100712550` (above n9C1²).
- **Valid triangular twists** from n9C1²: `K18` rows `(K9C1_i | M_i) i=1..3` plus `(0|K9C1 rows)`, random M∈F7^{3×9}, 60 twists; hitting preserved by upper-block shear (second block unchanged hits for nonzero second block); D range **2233–2463**; best twist Rphi **`1.296160400445`** (it26), best R2 `.760968636904`; all twists above product baseline `.859365582298`. No n18 improvement; no below n9/n18 record; no Rphi≤0.
- (Invalid earlier `01_extend_scan.py` twist construction omitted the second block rows; discarded.)

## 3. Coverage / limits

- n15: 1 product +343 shears s4=0 (φ=(s,0,0), L fixed); D423–649; ~7.3s.
- n18: 2 products +60 valid random triangular twists; D2233–2463; ~4.7s.
- No exhaustive n15/n18 shear/twist spaces; no multi-step shears/local search beyond these; no exact algebraic certificate; no all-n proof; no unconditional Theta claim; EOH out of scope; corridor unchanged.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase51/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_fixed_scan.py
```

| file | content |
| :--- | :--- |
| `scripts/02_fixed_scan.py` → `outputs/02_fixed_scan.json` | corrected n15 product+343 shears; n18 products+60 valid triangular twists; D-trie R2/Rphi/RJ/Rfull; minima/coverage |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 5. Handoff

- **New n15 Rphi record `.721743971163`** = ordered n12 D141 (`.569253308209`) ⊕ line3; R2 `.422840446770`, D423. Prior n15 `.726389806580` superseded.
- n15 343 shears did not beat product Rphi; best shear R2 `.378597393832` s[5,5,0,0].
- n18 record `.859365582298` verified; 60 valid twists all higher (best1.29616); no n18 improvement.
- No below-n9 Rphi, no Rphi≤0; coverage limited; no exact certificate; no unconditional Theta claim; EOH out of scope; corridor unchanged.
