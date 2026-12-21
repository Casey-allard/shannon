# p3-w03 — Prior-art and duplicate-risk audit (Pod 3, prior_art)

**Status: `numerical` (finite/numerical audit only; NOT a proof, NOT a candidate, no Θ(C₇) claim).**
**Final write location (roster update):** `runs/round1/pod3_globald/workers_lead/p3-w03/`. Nothing was written to the old `workers/p3-w03/` path.

## Files

- `script.py` — runs all 28 repository full-text searches over SSH on wick, parses only compact hit headers, reads the pod's `canonical_stats.json` (read-only), and writes `output.json`.
- `output.json` — 28 query result summaries, `hits_by_margin`, finite numerical checks, and the full 16-object duplicate-risk ledger.
- `submission.json` — agent `p3-w03`, pod `pod3_globald`, subteam `prior_art`, `is_candidate: false`, `status: "numerical"`, with the 28-query list.

Rerun (from this directory, or with the path adjusted):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

## Search performed (finite/numerical)

`ssh -o BatchMode=yes wick 'cd /home/callard/shannon && python3 scripts/archive_search.py "<query>"'` was run **28 times** (all exited 0; 28/28 returned nonzero hits). The 12 mandated queries were run first, followed by 16 targeted queries.

Mandated 12: `Bohr bias independent set`; `flat spectrum inverse theorem independent set`; `additive energy clique coupling`; `L4 Cauchy-Schwarz independent set bound`; `reverse hypercontractivity noise stability`; `entropy method independent set`; `Gowers U3 independent set`; `Fourier entropy independent set`; `heavy Fourier mode rank Bohr set`; `phase coherence S3 third moment`; `B0 Fourier leakage`; `spectral inverse participation ratio`.

Extra 16: `sixth Fourier moment`; `Fourier L1 L2 concentration`; `coordinate mutual information independent set`; `Bohr slab three consecutive cosets`; `log-volume entropy deficit`; `clique balance defect neighborhood`; `heavy b=1 modes mass fraction`; `flat spectrum record code max Fourier`; `pseudorandom independent set additive energy`; `Gowers uniformity norm record codes`; `spectral entropy deficit`; `reverse hypercontractivity`; `noise stability`; `three-point phase coherence S3_abs`; `B_0 leakage Fourier`; `additive collision normalized energy`.

Snippets/full logs were not stored; `output.json` keeps rank, stage, kind, path, line range, heading and tier (top 8 per query).

## Duplicate-risk ledger (a)–(p)

Verdict vocabulary: **duplicate/kill** = closed as an upper-bound engine or concretely killed in the map; **duplicate diagnostic** = same statistic/data as an existing bucket, not a new engine; **open-adjacent** = not auto-rejected by a named bucket, but no closed assumption is broken and no proved inequality exists yet.

| # | Pod-3 object | Closest Buckets | Verdict | Closed assumption broken? / duplicate-or-kill (specific) |
|---|---|---|---|---|
| a | `bohr_linf_bias = max_{χ≠0} |x̂(χ)|/M` | 18, 17, 9 | duplicate diagnostic | None. Same object as exp111–113 multi-mode Bohr bias; blocked by the missing inverse theorem. Map already has d=4 M=95 (M^{1/4}=3.122, M/θ⁴=0.784) flat at max\|x̂\|=0.2987 vs 108-record 0.6846; any universal bias lower bound above 0.2987 at comparable density fails at d=4. stage41 M2 also tabulates the same `ρ_lin=max|x̂|/|C|`. |
| b | nonprincipal L4 additive-energy ratio | 12, 9, 17 | duplicate/kill | Breaks nothing new; repeats the Bucket-12 U²/L4 Cauchy–Schwarz closure, whose sharpest lower bound is only (3/7)^d (vacuous). Canonical `l4_energy_over_M4` = 4.4117, 6.1834, 4.2865, 14.2889, 8.3491 (nonmonotone); `additive_energy_random_ratio` is literally identical to it in `canonical_stats.json` (not separately random-normalised). |
| c | nonprincipal b=1 mass minus flat expectation | 18, 9, 17 | duplicate diagnostic | None. Re-centres the exp111 b=1 mass diagnostic. **Finite numerical kill of positive excess:** flat nonprincipal expectation 2d5^{d−1}/(7^d−1) = 0.416667, 0.371891, 0.318748, 0.265622 (d=4..7); record nonprincipal b=1 fraction = 0.634240, 0.535650, 0.353363, 0.200494 (M3670), 0.241865 (M3686); excess = +0.217573, +0.163759, +0.034615, **−0.065128**, **−0.023757**. Both d=7 records are below the flat expectation. |
| d | nonprincipal spectral entropy deficit per coordinate | 18, 9, 7, 21 | open-adjacent | No specific closed assumption broken. Fourier-magnitude entropy of p(χ)=|x̂(χ)|²/Σ_{ψ≠0}|x̂(ψ)|² is not the classical Shannon/Ingleton entropy method of Bucket 7, nor pure weighted-Parseval water-filling of Bucket 21. But it is a 2-point/spectral functional only, hence on the closed side of the Buckets 25–27 walls; no chain rule or proved global inequality was found. Diagnostic only. |
| e | normalized clique-balance defect `(3^d M²−7^d M)/(7^d M²)` from `Σ_{e∈{0,±1}^d} r(e)=M` | 19, 25, 26, 27 | duplicate/kill | Breaks nothing new; this is the local closed-neighbourhood/clique-fibre family. Its only d-dependence is the 3^d fibre that yields Bucket 27's (3/7)^d local decay; Bucket 19's cube-hole defect is asymptotically dead since (2θ/7)^d=0.9479^d→0; Bucket 27 proves fixed-level local conditioning converges to θ(C₇); Buckets 25–26 prove degree-2/clique-cut LPs saturate at d≥4. Algebraically the defect is `(3^d M)/7^d − 1/M`, whose leading factor at M≈θ^d is `(3θ/7)^d=1.4219^d` (local count, not an obstruction). Pillar 30-3C (stage30) already gives a complete obstruction on closed-neighborhood `I+A_G` and k-clique tensors. |
| f | sixth Fourier moment | 12, 9, 17 | open-adjacent | Not one of the 28 hard-closed buckets, but pure additive/spectral moment: L^{2q}/Hölder use is Bucket 9/17 (exponential headroom), Cauchy–Schwarz use is Bucket 12. **Exact prior-art hit:** F17-C2 “Non-junta sixth-moment bound” (`2026-12-18_pan-math-synthesis/wave1/LEDGER.md` L407–L416) already defines `R₆(x)=m₆(x)/(15 m₂(x)³)` and poses the non-junta marginal-rigidity bound as a conjecture (Pathway I of Open Lemma 33-A-G8). No proved global inequality; do not re-pitch generically. |
| g | F₇-rank of heavy b=1 modes | 18, 17 | duplicate diagnostic | None. Exactly exp111's full-rank r=d heavy-mode analysis (plus exp112 r=2 SDP, exp113 flattening SA). Canonical ranks are **4,5,6,7,7 — saturated at d for every record**, zero headroom, and threshold-dependent (heavy count 34,52,70,72,70 at default 0.25). Saturation gives no inequality against flat spectra. |
| h | 3-consecutive-coset slab concentration | 18, 17 | duplicate diagnostic | None. Map §5 Target (a) already reports 88–93% mass in 3 consecutive cosets (exp111). `c7_new_math/cycle6/sift/cycle6_sift.md` L10–L20 (Theorem S6.1) already gives a quantitative heavy-mode 1D slab capture lower bound via an exact 28-angle LP. Description of observed Bohr structure, not an upper-bound engine; exp111's flat d=4 M=95 is the opposing counterexample. |
| i | per-coordinate log-volume entropy deficit | 18, 7, 1, 21 | open-adjacent | No specific closed assumption broken. As Bohr-volume capture it is a Bucket-18 diagnostic needing the missing inverse theorem; as physical-space entropy chain rule it lies inside Bucket-7's closed Shannon/ZY/Ingleton LP; not the packing of Bucket 1 nor pure Parseval of Bucket 21. No repository derivation of a global-in-d upper bound found. Diagnostic only. |
| j | Fourier L1/L2 concentration per dim | 9, 17, 21, 12 | duplicate diagnostic | None. Pure Fourier norm/effective-support statistic; norm/Hölder and Parseval-only arguments are the closed Buckets 9/17/21 with exponential headroom, and the fourth-moment version is Bucket 12. By Cauchy–Schwarz its value is ≤√(#modes); it sees heavy-vs-flat modes but no phase/physical positivity, so cannot exclude a flat B≥1 spectrum. |
| k | mean pairwise coordinate mutual information | 7, 18, 19 | duplicate/kill | Repeats the Bucket-7 closure: pairwise MI is 2-variable classical Shannon information, inside the Shannon/Zhang–Yeung/Ingleton LP that already yields rate 3.5 (verified there for C₅², C₇² under all 24 ZY permutations and Ingleton; multi-letter covers give n/k θ(H)≥θ(G)). A genuinely non-Shannon/non-classical inequality would be needed; the MI diagnostic supplies none. |
| l | IPR per coord | 12, 9, 21 | duplicate/kill | Same fourth-moment/additive-collision invariant as (b)/(m), monotone rescaled. Breaks nothing beyond Bucket 12; inherits the vacuous (3/7)^d L4 Cauchy–Schwarz lower bound. stage41 M2 (`M2_SPECTRAL_PRIMAL_AND_CUBE_GEOMETRY.md` L38–L68) already tabulates the explicit 4-point inverse participation ratio `M_eff=(Σ_{Z₃,w≥3}|x̂|²)²/Σ|x̂|⁴` for 108/367/1109/3686. |
| m | normalized additive collision `E_add/M³` | 12 | duplicate/kill | Exact duplicate of Bucket-12 object `E_add/|I|³` (map quotes 0.704→0.494→0.246 for d=1..3; U³ 0.407→0.161→0.0273). Closure: U²/Cauchy–Schwarz-only additive energy; random E expectation 1.0000 and 4.717^d expected edges. No global-in-d obstruction follows. **Normalisation trap:** `canonical_stats.json` stores `Σ|x̂|⁴/M⁴` labelled `l4_energy_over_M4`, differing from `E_add/|I|³` by a factor M; never quote interchangeably. |
| n | S₃/S₃,abs phase coherence | 22, 27 | duplicate/kill | Bucket-22 prior kill (exp122–123): real d=7 M=3686 hits **100% of S₃** with eff=0.1003 while S₃,abs has a **10× surplus**, so raw phase-frustration bounds fail (absolute phase surplus outgrows the total exponentially). A41-1 (`2026-12-19_a41-1-bispectrum-c7pow5/README.md` L1–L30) adds a closed 3-body bispectrum / C₇⁵ 3-point SDP frontier. Bucket 27's fixed-level 3-point hierarchy also converges to θ(C₇)^d. |
| o | nonprincipal B0 leakage | 22, 17, 18, 9 | duplicate/kill | Bucket-22 (exp122–123) already computes macroscopic B0 leakage and shows zero-phase leakage decays as (5/7)^d→0. Finite numerical: canonical `b0_nonprincipal_mass_fraction` = 0.066170, 0.058620, 0.038324, 0.017431 (M3670), 0.020369 (M3686), against (5/7)^d = 0.260308, 0.185934, 0.132810, 0.094864; records are **3.2–5.4× below** the decaying benchmark (map quotes 3.0–4.9×). Closed assumption: leakage is a non-vanishing optimal-face obstruction — it is not. |
| p | heavy b=1 mass fraction | 18, 9, 17 | duplicate diagnostic | None. Exact exp111 statistic: canonical `b1_mass_fraction_total` = 0.6057, 0.5240, 0.3500, 0.1996, 0.2408 and nonprincipal 0.6342, 0.5356, 0.3534, 0.2005, 0.2419 (d=4..7). Roughly ×0.83 per dimension from d=4 to d=7, already below flat expectation at d=7 (item c). Bucket 9 notes b=1 dominates the negative eigenspace at d=3 but only O(d) vs 2.11^d mass. Cannot be a positive d-uniform lower-bound margin on records. |

## Concrete hits that kill or materially weaken a margin

1. **(c)/(p): b=1 excess over flat is negative at d=7.** Both canonical d=7 records (M=3670 and M=3686) have nonprincipal b=1 mass below the uniform-flat expectation (excess −0.0651 and −0.0238). Heavy b=1 mass fraction falls from 0.634 at d=4 to 0.200–0.242 at d=7.
2. **(a): flat counterexample already at d=4.** exp111's M=95 record has max nonprincipal |x̂|/M = 0.2987 at M/θ⁴=0.784, vs 0.6846 for M=108. No universal bias lower bound above 0.2987 at comparable near-record density can hold.
3. **(n): raw S₃ phase coherence is already killed by Bucket 22/exp122–123:** d=7 M=3686 reaches 100% S₃ with S₃,abs 10× surplus.
4. **(o): B0 leakage decays as (5/7)^d and the records are 3.2–5.4× below it** — not an obstruction.
5. **(b,l,m): additive-energy/L4/IPR are one fourth-moment invariant**, closed by Bucket 12; the canonical “random ratio” field is not an independent random-normalised quantity. Normalisation differs by a factor M between `l4_energy_over_M4` and `E_add/M³`.
6. **(g): full F₇-rank is saturated at d (4,5,6,7,7)** on all records (threshold 0.25); it has zero headroom as a higher-is-better margin.
7. **(e): the clique-balance defect is local 3^d closed-neighbourhood counting**, already accounted for by Buckets 19/25–27 and Pillar 30-3C; at M≈θ^d its leading term grows as 1.4219^d, merely a local fibre count.
8. **(f): sixth moment already has a named conjecture (F17-C2)** with no proof; (d) and (i) are open-adjacent diagnostics with no repository theorem turning them into a global-in-d bound.

## Overall verdict

**No Pod-3 margin object in (a)–(p) was found to break a new closed assumption relative to Buckets 1–28.** The Fourier-magnitude objects are already the diagnostics of Buckets 9/12/17/18/21/22; the genuinely not-yet-closed objects (d, f, i) are open-adjacent diagnostics without a proved global-in-d inequality. Nothing here kills the entire Pod-3 program, but none of (a)–(p) alone is a new upper-bound engine. Status remains `numerical`; this is not a proof and not a candidate.
