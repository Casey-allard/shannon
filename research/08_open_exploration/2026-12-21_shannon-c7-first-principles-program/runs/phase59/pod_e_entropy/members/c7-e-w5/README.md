# c7-e-w5 — Phase 59: FULL Base1 n21 shear scan audited COMPLETE (58825 canonical ≡117649); no improvement below s0 baseline; zero below n18/n9/≤0

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-236`. **Harness PASS 7/7** (`outputs/ptc_phase59_report.json/.txt`).

## Full coverage / dump / hash
- **w1 final** `outputs/n21_shear_scan.json`, status `complete_full_scan`, **58825 canonical rows, unique**, set equals canonical enumeration `{s=0} ∪ {s<−s lex}` of F7⁶ (58825); canonical + negated partners covers all **117649** shears.
- **SHA256:** `8ce28bce179a03fd3ef177b50ca674dd09570217b48675994c56e43f327f3b1a` (matches lead/w1).
- Rows columns s0..s5,D,R2,Rφ,RJ,Rfull; independent parse confirms 58825 rows, canonical set equality, unique, zero missing/extra.
- **w2** final not yet present at audit time; its checkpoint (partial, 44000 unique rows, subset of w1 canonical) agrees on all 44000 common rows: D mismatches0; max |diff| R2 `8.5e−13`, Rφ `1.0e−12`, RJ `1.0e−12`, Rfull `5.4e−13`. w2 partial stats best Rφ still s0 `.1.0118562452519053`. No conflict.

## Full-scan exact results (w1; independently verified best)
- **Rφ min = `.1.0118562452516464` at s=(0,0,0,0,0,0), D=5043, R2 `.604154186391364`, RJ `.48651035736396064`, Rfull `−.01303767395266231`.** This is s=0 product K18 n9C1²⊕line, equal to n21 old record `1.011856245252`; **not below n18 record `.859365582298985?` (`.859365582298`)**; no second-order shear beats s0.
- Rφ max `1.4695540215336331`; mean `1.308104759507032`; median `1.313593247403579`.
- R2 min `.5397811456906769` at s=(1,2,5,0,0,0), D=5945, Rφ `1.0980035482345922`, RJ `.4022549251178411`, Rfull `−.17562828389489438`; R2 max `1.088406851537826`; all positive — **no negative R2**.
- D range **4723–9873**, **268 distinct**; Z constant 7.832192218161; counts: **below n18 record 0; below n9 `.429682791149` 0; Rφ≤0 0; R2≤0 0; Rφ below s0 baseline 0**.
- 20-bin Rφ histogram counts `[1,0,4,26,68,328,892,1692,3822,5100,7014,5670,4018,5104,6812,6388,6204,3778,1386,518]` (edges 1.011856→1.469554); R2 histogram counts `[12,56,311,860,1666,2358,3008,4082,5320,5942,6106,6052,6214,6798,5250,2568,1240,584,290,108]` (edges .539781→1.088407). w1 own histogram [21,3714,23268,31822] for bins [1.0,1.1,1.2,1.3,1.5] consistent.

## Independent exact recompute (rank7/hitting823542/D/Rφ/R2)
Own evaluator: K9 box9 syndrome preimages; X18(s)=X9(sA)×X9(sB); D21(s)=K18perp×0 ∪ X18(−s)×V ∪ X18(s)×(−V), V=(1,1,6); exact scalar φ trie; direct rank/hitting over all 7⁷−1=823542 nonzero codewords.
- **s0:** D5043, rank7, **hitting bad0/823542**, Z7.832192218161, Ea6.566823679619, target3.866956903558, Rφ `1.011856245252078`, R2 `.604154186391841`, RJ `.486510357363798`, Rfull `−.013037673952454`; matches dump to `4.3e−13`/D exact. Row diff Rφ `4.31e−13`, R2 `4.77e−13`, RJ `1.63e−13`, Rfull `2.08e−13`.
- **R2-min s=(1,2,5,0,0,0):** D5945, rank7, **hitting bad0/823542**; independent Rφ `1.098003548235`, R2 `.539781145691`, matches dump to `<1e−9`; positive R2.
- **s↔−s symmetry independent recompute:** pairs s=(1,2,3,4,5,6), (0,0,0,0,0,1), (2,0,1,0,0,0), and s0: D equal; max |ΔRφ| `4.44e−15`, |ΔR2| `7.99e−15`; sign symmetry exact. Only sign symmetry is Rφ-invariant (block swap may alter sequential Rφ), so 58825 canonical is valid.
- **w3 theory:** correct construction K18 n9C1² D1681/Rφ .859365582298; F7⁶=117649, s↔−s exact58825; D range4723–9873; no sharp bound/no scan claim; no overclaim.
- **w4 audit_n21:** early audit recorded `full_outputs_present_in_w1_w2=False` at its run time (before full dumps), only sample/MITM recompute; superseded by this full audit. Its sample comparisons had allmatch True when dumps present? At audit time partial; not relied on for full coverage.

**Conclusion:** Full finite Base1 shear family **exhausted**: all117649 shears via 58825 canonical symmetry; global min Rφ is s0 `1.0118562452516464`, **above** n18 record `.859365582298`; no below-n18/n9/≤0; no negative R2; no improvement/counterexample. No all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase59_harness.py`.
