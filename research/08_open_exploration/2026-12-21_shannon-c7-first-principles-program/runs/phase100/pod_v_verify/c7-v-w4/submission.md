# c7-v-w4 — Phase-100 FINAL: **rigorous restricted hyperplane-mass upper bounds** for B=n21,n24new,n30new via verified disjoint spanning-basis certificates; all six below thresholds; derived **no-gain theorem for effective image U(W) not⊆span(t_A)** (all six gain upper bounds strictly negative); no counterexample/new record. **NOT unrestricted H**; ambient rank(U)≥2 does not imply rank(U|_W)≥2; scalar effective-rank≤1 case is separate honest gap. Recurrence-only, **not Θ/capacity**; Rφ sole live positive unproved; R₂ dead finite; α(C7⁴)=108 never upper; n2 OPEN.

**5 entries** S100-01..04,ALL100-01. `submission.json` sha256 `17125e1f907188a98f7a933f80fa9ad5d5e6a6104b548246fa269c5802f0263f`.

## S100-01 — Authoritative B/K/D and rigorous restricted H bounds
Reconstructed authoritative K_B/D_B/ranks: n21 rank7,D7721,dimW13,Z7.832192218161072; n24new rank8,D22755,dimW14,Z10.509473441956603; n30new rank10,D355543,dimW19,Z18.922399020411333. Weight histograms in summary/receipts.

Simple low-weight spanning basis pair-mass bound failed thresholds (min spanning weight7 pair masses .00413969/.00308511/.00171347 → H≤.99586/.99691/.99828). We therefore packed **many disjoint spanning bases**: certificate rows globally disjoint; every basis F7-independent full-space rank=`dimW`; recomputed pair masses match certificate minpairs to ≤6.6e−15.

| B | dimW | bases | Σ min pair mass m_B | H_restricted≤1−m_B | Hthr n21=.9894596 | Hthr n12=.9318243 |
|---|---:|---:|---:|---:|---:|---:|
| n21 | 13 | 420 | 0.085510700587342 | 0.914489299412658 | below | below |
| n24new | 14 | 1336 | 0.084502135079980 | 0.915497864920020 | below | below |
| n30new | 19 | 3983 | 0.068501341386737 | 0.931498658613263 | below | below |

**Scope:** only for `a` nonzero on `W=span(D_B)`. For a annihilating W, P_B(a·y=0)=1 but target stays in span; those are excluded. Certificate sha256: n21 `5ab391a8…`, n24new `514a0f70…`, n30new `cbb974e7…`. n30 margin to Hthr n12: `.0003256085`.

## S100-02 — Derived no-gain theorem for U(W) not⊆span(t_A)
If U(W) not⊆span(t_A), separation gives β vanishing on t_A but nonzero on U(W); a=U^Tβ nonzero on W. Let P_bad=P_B(a·y≠0)≥m_B. On bad rows target is outside span(t_A), hence outside {0,±t_A}, loss≥μ_A; on other rows target∈span(t_A), gain≤δ_A. Thus expected gain ≤δ_A−(δ_A+μ_A)m_B:

| outer A | B=n21 | B=n24new | B=n30new |
|---|---:|---:|---:|
| n21 | -0.004234428105 | -0.004177462910 | -0.003273715628 |
| n12 | -0.000903136449 | -0.000850591080 | -0.000016963911 |

All six strictly negative (smallest margin n12/n30new −1.696e−5). Therefore no F2 map with U(W) not⊆span(t_A) improves Rφ / beats additive, regardless of ambient rank dim≥2; covers effective image outside line. No counterexample found; actual U strictly worse.

## S100-03 — Linear algebra audit / honest gap
- **Ambient rank(U)≥2 does NOT imply rank(U|_W)≥2.** W may be smaller than ker K_B (n21 13 vs14; n24new14 vs16; n30new19 vs20).
- Hyperplane theorem applies only to **U(W) not⊆span(t_A)**. Cases: U(W)=0 → target0 additive no gain; dim U(W)=1 line not⊂span(t_A) → nonzero targets outside low cosets, loss, no gain; **dim U(W)=1 line⊂span(t_A)** → effective scalar functional ℓ on W, **not excluded by H bound**; needs separate scalar/general-map proof. Phase98/99 finite rank1/pair searches negative but not exhaustive all functionals/multicolumn for n24new/n30new; honest gap.
- Do **not** claim unrestricted H_B or all rank≥2 maps.

## S100-04 — Ledger
No new numeric candidate/record; Phase97/98/99 γ21/.p*/closure baseline unchanged. γ21=.04507545880914533 remains best validated recursive rate; recurrence-only, not Θ/capacity. Rφ sole live positive unproved; R₂ dead finite; α(C7⁴)=108 never upper (authority108–112 Lean114); n2 OPEN; corridor unchanged.

## Verdicts
| id | verdict |
|---|---|
| S100-01 | VALID restricted rigorous H bounds .9144893/.9154979/.9314987 via 420/1336/3983 verified disjoint spanning bases; below both thresholds; not unrestricted H |
| S100-02 | VALID no-gain theorem U(W) not⊆span(t_A): six gain upper bounds all<0; covers effective image outside line |
| S100-03 | VALID rank caveat; scalar effective rank≤1 gap honest; basis-only bounds failed thresholds; no overclaim |
| S100-04 | VALID no new record; baseline unchanged; recurrence-only not Θ |
| ALL100-01 | PHASE100 FINAL: restricted bounds + outside-span theorem; scalar gap; no new candidate; recurrence-only not Θ/capacity; α108 never upper; n2 OPEN |

## Receipts
- `outputs/audit_phase100_cert_verify.json` + `.out` — certificate rank/disjoint/minpair verification and gain bounds
- `outputs/audit_phase100_pack_bases.json`, `outputs/n21_cert.bin`, `n24_cert.bin`, `n30_cert.bin` — certificates
- `outputs/audit_phase100_final_summary.json`; `outputs/audit_phase100_basis_fast.json`
- `scripts/basis_fast100.py`, `scripts/pack_full100.cpp`, `scripts/build_submission100.py`
- `submission.json` — **5 entries** S100-01..04,ALL100-01; sha256 `17125e1f907188a98f7a933f80fa9ad5d5e6a6104b548246fa269c5802f0263f`
