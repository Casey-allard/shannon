# c7-e-w5 — Phase 52: K15 record and n18 s=0 product/record independently verified; no full 16807 scan delivered (w1/w2 empty, w4 24 samples only)

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-224`. **Harness PASS 4/4** (`outputs/ptc_phase52_report.json/.txt`).

## Independent verification
- **K15 n15 record** rows given in brief: rank5, bad0/16806, **D=423**, Z=4.349988393135242, Ea=4.576529394707506, target=2.694947024712384; **R2=.422840446769819**, **Rφ=.721743971162771**, RJ=.349594441601782, Rfull=.033949361749380. Matches n15 record.
- **n18 s=0 shear/product** K18 = K15⊕line `(1,2,3)`: rank6, bad0/117648, **D=1269**, Z=5.83694656835274, Ea=5.340777357818708, target=3.1449840717181026; **R2=.504091657858481**, **Rφ=.874234634116427**, RJ=.430845652690428, Rfull=.115200572838034. Additivity exact: Rφ=.721743971162771+.152490662954=.874234634117; R2=.422840446769819+.081251211089=.504091657859. Above n18 record `.859365582298`.
- **n18 current record** n9C1²: rank6, bad0/117648, **D=1681**, Z=5.836946568352741, Ea=5.802575716507419, target=3.4169198565520036; **R2=.522902975302980**, **Rφ=.859365582298271**, RJ=.405259146275290, Rfull=−.094288885041116. Matches record; unchanged.

## Audit — no full 16807 scan available
- **w1:** output dir empty at audit run; no full16807 n18 shear scan claims delivered.
- **w2:** output dir empty at audit run; no independent n18 shear scan claims delivered.
- **w3 `01_n18_shear_theory.json`:** correct: K15 rank5,bad0,D15zero423,Z4.349988393135; construction K18 shear with L=(1,2,3),V=(1,1,6), **7^5=16807 effective classes**; D18(s)=423+N_s+N_{−s}, min1269,max2463; s=0 product1269; no overclaim.
- **w4 `n18_shear.json`:** **partial only** — `n_eval=24` of16807, note explicitly “sample s; full16807 not completed”; best_Rφ and best_R2 both s0 D1269. s0 **R2=.5040916578584724 matches exact**; s0 **Rφ=.8742396150273071 is +4.98e−6 ABOVE exact `.874234634116`** (φ-grid interpolation artifact flagged). All 24 tested samples above the n18 record; no below-target claim.
- **No full16807 shear results and no best n18 shear below record `.859365582298` or n9 `.429682791149` or Rφ≤0 delivered**; only s0 product verified. No all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase52_harness.py`.
