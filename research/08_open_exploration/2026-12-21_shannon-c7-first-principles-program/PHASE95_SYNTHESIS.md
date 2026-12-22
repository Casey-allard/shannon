# Phase 95 synthesis — F2 coset mixing breaks eight base records and 91 lengths

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; major finite structural record improvement;
corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-95 ledger: **28 entries, 0 solution claims**.

## Full coset spectra and the mechanism

Full F2 coset spectra were feasible and decisive:

- n18 D2069: all 7^6=117,649 cosets — zero coset is the **unique global
  minimum**; no n27 improvement via n18×n9.
- n15 D563: all 7^5=16,807 cosets — zero coset unique global minimum;
  no n24 improvement via n15×n9.
- n12 D153: all 7^4=2,401 cosets — the nonzero ±t12=(0,0,0,2) coset
  has R_phi `.5555363850341766` < baseline `.5590882802896151`.
- n21 D7721: ±t*=(0,0,3,0,0,6,0) has R_phi `.9463024739082154` <
  zero-coset baseline `.9468978101681191`.

Single-column F2 mixing `K=[[U,K_A],[K_B,0]]` with `U[:,j]=−t_A` then
improves eight base records.  All were verified with rank/RREF, exact D
counts, hitting, and exact Decimal additive coset values; w5 passed
435 checks and w2 independently reconfirmed all 8 and 91 propagated rows.

## Eight new base records

| n | rank | D | new R_phi | delta |
|---|---:|---:|---:|---:|
| 24 | 8 | 22,755 | **1.0992368116137702827…** | .00015166150799925 |
| 33 | 11 | 1,158,705 | **1.5042213188876498896…** | .00176477157008452 |
| 36 | 12 | 4,262,875 | **1.6340958666492455940…** | .00028689956985993 |
| 39 | 13 | 15,665,893 | **1.7667507189269575151…** | .00029579490118986 |
| 42 | 14 | 58,460,833 | **1.8934998254350485577…** | .00029579490118986 |
| 45 | 15 | 175,382,499 | **2.0459904883886988817…** | .00029579490118986 |
| 48 | 16 | 736,296,971 | **2.1857160061436684935…** | .00006591708380973 |
| 51 | 17 | 2,698,013,711 | **2.3122272948665061890…** | .00030373486906307 |

Relevant new R2 values (all positive): n24 `.6917763957124296`,
n33 `.9495632645322720`, n36 `1.0417546075788562`, n39
`1.1381349269086839`, n42 `1.2207055776004035`, n45
`1.3019567886890565`, n48 `1.2808914927010349`, n51
`1.3743543239696109`.

n24/n33/n36/n39 have explicit or direct D verification; larger D use
the exact coset-factor theorem and RREF/hit proofs.  Hitting counts are
7^rank−1 nonzero bad0 by the triangular factor theorem.

## Propagation: all multiples of 3 from 24 to 300

New min-plus propagation over the new base records gives **91 improved
lengths: every multiple of 3 from n24 to n300, except unchanged n27,n30**.
Representative new records:

- n54 `2.4511191290557690980…` (rank18, D8,946,361,305)
- n57 `2.5809847814860348771…` (rank19, D32,913,448,979)
- n60 `2.7136485290950767236…` (rank20, D120,955,463,477)
- n63 `2.8403976356031677662…`
- n66 `2.9927366370488188404…`
- n69 `3.1323759985265343548…`
- n72 `3.2591251050346253975…`
- n240 `10.8331244067748196283…`
- n300 `13.5464771409687064926…` (rank100)

All 91 exact values, ranks, D products and R2 sums were independently
verified; most elaborate D sets use additive/product identities rather
than full enumeration.  Smaller records n3,n6,n9,n12,n15,n18,n21 and
n27,n30 remain unchanged, as do the non-multiples-of-3 values.

No R_phi≤0 and no negative R2 at any new record; R_phi remains the sole
live positive entropy relaxation.
