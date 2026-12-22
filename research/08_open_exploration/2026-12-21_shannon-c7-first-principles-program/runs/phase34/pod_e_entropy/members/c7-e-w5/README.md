# c7-e-w5 — Phase 34: independent n18 D-trie direct sums; R2/R_phi positive, none beat n9 .00629; H−L=12ln7−18lnθ=1.7642078122

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-170`. **Harness PASS 3/3** (`outputs/ptc_phase34_report.json/.txt`).

## Independent n18 D-trie direct sums
`D=K⊥∩{0,±1}^18`; direct-sum D as Cartesian products; leaf weights `u1^wt/Z`; node masses give `C_i`; `R2=ΣE[−lnC_i]−Ea ln1/u`, `R_phi=ΣEφ(C_i)−Ea ln1/u`. All basis rank6, D orthogonality sampled, `m=Z/|K⊥|=θ^−18` error `<1e−11`.

| K (n=18) | D | R2 | R_phi | R_J | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **n9best⊕n9best** | 1521 | **.012581517534** | **1.032863149578** | −.041645140200 | .006351569738 |
| n6lead^3 | 2197 | **.570760419079** | **.986460151678** | .316946300698 | −.196041002454 |
| n6K*^3 | 1331 | **.092241323925** | **.984583735418** | −.061194359879 | .144513333236 |
| n6lead²⊕n6K* | 1859 | **.411254054027** | **.985834679591** | .190899413839 | −.082522890558 |
| n6lead⊕n6K*² | 1573 | **.251747688976** | **.985209207505** | .064852526980 | .030995221339 |
| H-line^6 | 729 | **.487507266532** | **.914943977722** | .487507266532 | .487507266532 |

Tensor additivity exact (n9best⊕n9best=2×n9best; n6lead^3=3×; etc.). **n9best pair R2 `.0125815 > .0062908` (no further drop below n9); all R2/R_phi positive.** D-trie cost small (each <0.03 s).

## H−L n18
`H(p)−L18=ln7^12−18lnθ=12ln7−18lnθ=1.764207812223` positive =6×n3 `.294034635370`; all direct-sum R_phi below H−L (max1.03286).

## Phase-34 audit
- **w2 `01_n18_hitting_scan.json`:** 48 n18 planes; **min R2 `.012581517534` at n9best⊕n9best**; **min R_phi `.984583735418` at n6K*^3**; min R_J `−.0611943599`; min R_full `−.9153307374` at `shear_n6lead3_3`; **any_R2_le_0=False, any_Rphi_le_0=False**; Hcube range1287–3035. No R2/Rphi≤0; no drop below n9 `.00629`.
- **w3 `01_n18_theory.json`:** PG(5,7)=19608 points/117648 nonzero vectors, K⊥=7^12=13,841,287,201; H−L matches; direct sums match our n9best pair/n6 triples (others quoted prior phases); corrections: 36 affine hyperplanes (2n) each7^5=16807, and specific n6bestR2 Rphi `.327422050` pairing; theory qualitative, no n18 exhaustive/minimum proof.
- **w4:** only `hitting6d_n18.log` with 8 direct-sum/shear lines, no JSON. Values for n9 pair/n6 triples match ours; extra n15⊕line etc in log not independently re-evaluated; no w4 minima/counterexample accepted; partial deliverable.
- **w1:** no new n18 JSON at audit run; old trie15 files not n18; no w1 n18 claims accepted.
- **No R2/R_phi≤0** in our six direct sums or w2 48-plane scan; no drop below n9; no general n18 shears/exhaustive negative; no all-n proof; R_J/R_full positivity already refuted; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase34_harness.py`.
