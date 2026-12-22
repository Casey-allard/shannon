# c7-e-w2 — Phase 50: all 343 n12 rank-1 shears × 5 n9 bases — no Rphi improvement

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-218`) |
| Target | locate shear construction; scan all343 shears from n9bestR2 and orbit5/6/greedy n9 bases (+order variants for best) for Rphi; exact rank4/hitting/D-trie/R2/Rphi; seek below n9 `.429682791149` or improve n12 `.569253308209` |
| Status | **no improvement** — 1,715 shears (343×5 bases) evaluated exactly; best Rphi **`.582173454103`** at `n9bestRphi`, `s=[0,0,0]` (split baseline), above n9 `.429682791149` and above n12 record `.569253308209`. Best R2 `.040428933615` at `n9bestgap`, `s=[3,5,5]`/`[4,2,2]` (D149, known witness), no Rphi≤0. Order-swap variants do not lower best Rphi. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_shear_scan.py`, `outputs/01_shear_scan.json` |

---

## 0. Shear construction (located/verified against Phase44 w1)

From Phase44 `w1_n12_nonsemigroup/scripts/01_n12_shear_scan.py`:
`K12=span{(k9,0)} + span{(u,L)}`, rank4, line `L=(1,2,3)`; equivalently
rows `(v_i | φ_i)` i=1..3 plus `(0|L)`, φ_i=(s_i,0,0) after choice
`V=(1,1,6)∈ker L`, s∈F7^3 (343 effective shears). All shears hitting
by construction: nonzero last-block multiple of L hits, or K9 part hits.
D12 built from D9 syndromes:
`syn=0,d3=0`; `syn=-s,d3=V`; `syn=s,d3=-V`; weights `u^{wt}`.
D sizes **99–175** across bases; all rank4/hitting verified by construction
and witness checks. 1,715 shears evaluated in ~5.5s scan + ~1s order swaps.

## 1. Bases and per-base minima over all343 shears

| base (K9) | D range | min R2 (s) | min R_phi (s) |
| :--- | :--- | :--- | :--- |
| n9bestR2 | 117–169 | .049675300895 `[0,6,4]` | .616756646360 `[1,6,6]` |
| n9bestRphi | 119–169 | .278329658040 `[1,4,5]` | **.582173454103 `[0,0,0]`** |
| n9orbit6split | 117–175 | .352755895203 `[0,0,0]` | .625667454901 `[0,0,2]` |
| n9orbit5split | 99–169 | .174836667606 `[0,5,0]` | .625041982814 `[0,0,2]` |
| n9bestgap | 99–163 | **.040428933615 `[3,5,5]` (also [4,2,2])** | .609059909037 `[5,4,4]` |

Global over 1,715 shears:
- **min Rphi `+.582173454103`** at `n9bestRphi,s=[0,0,0]` (D123),
  R2 `.342702698740`, R_J `.283880784226`, R_full `.034106768568`.
- **min R2 `+.040428933615`** at `n9bestgap,s=[3,5,5]`/`[4,2,2]`
  (D149; matches Phase44 nonproduct witness; Rphi `.661998980405`,
  R_J `−.003234735524`, R_full `−.035`? see JSON).
- min R_J `−.003234735524` at n9bestgap witness; min R_full
  `−.252833702285` at n9bestRphi `s=[0,2,6]` (known relaxation only).
- **below n9 Rphi `.429682791149`: NO; improve n12 Rphi `.569253308209`:
  NO; Rphi≤0: NO.** Best Rphi is the split `u=0` baseline of the
  n9bestRphi base; all nonzero shears are higher.

## 2. Order variants (all66 single swaps of best-Rphi shear per base)

- n9bestR2: best-swap Rphi `.603103203850` order `[0,1,2,9,4,5,6,7,8,3,10,11]`; best-swap R2 `.158822083290`.
- n9bestRphi: Rphi stays **`.582173454103`** at identity; best-swap R2 `.194871535782`.
- orbit6: best-swap Rphi `.624174623276` order `[0,1,4,3,2,5,6,7,8,9,10,11]`.
- orbit5: best-swap Rphi `.609010513787` order `[6,1,2,3,4,5,0,7,8,9,10,11]`.
- n9bestgap: best-swap Rphi `.601825678276` order `[0,1,2,3,6,5,4,7,8,9,10,11]`.
- **Best Rphi over all order variants remains `.582173454103`**
  (identity n9bestRphi); global best order R2 `.085920592006` (orbit5)
  still above the unpermuted n9bestgap shear R2 `.040428933615`.
- No order variant reaches n9 `.429682791149` or improves n12 `.569253308209`.

## 3. Coverage / limits

- 5 n9 bases × all343 shears =1,715 exact D-trie evaluations (D99–175;
  ~6.5s), plus all66 swaps of best-Rphi shear per base (330 order evals).
- Construction fixed L=(1,2,3), V=(1,1,6), φ_i=(s_i,0,0), base coordinate
  order; no multi-step shears/local edits; not exhaustive over all n12
  hitting planes/orders; no exact algebraic certificate; no all-n proof;
  no unconditional Theta claim; EOH out of scope; corridor unchanged.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase50/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_shear_scan.py
```

| file | content |
| :--- | :--- |
| `scripts/01_shear_scan.py` → `outputs/01_shear_scan.json` | n12 rank4 shear construction; 5 bases×343 shears D-trie R2/Rphi/RJ/Rfull; per-base/global minima; 66-swap order variants |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 5. Handoff

- 1,715 shears scanned; best Rphi `.582173454103` (n9bestRphi s=0, D123);
  best R2 `.040428933615` (n9bestgap s=[3,5,5], D149).
- No below-n9 Rphi, no improvement of n12 `.569253308209`, no Rphi≤0.
- Order variants do not improve; coverage limited to 5 bases×343 shears;
  no exact certificate; no unconditional Theta claim; EOH out of scope;
  corridor unchanged.
