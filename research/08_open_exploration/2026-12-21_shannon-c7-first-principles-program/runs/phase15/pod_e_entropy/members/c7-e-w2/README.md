# c7-e-w2 — Phase 15: support-bound gap `Sgap` and small `Λ` search — all positive; min Λ `.129620` at p*

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-115`) |
| Target | compute a-distribution, `μ=nΛ`, support bound `Sgap=E[log C(n,a)+a ln2]−μ ln(1/s)` on u1-face LP vertices/mixtures n=2,3, products and s=.6 candidates; find min Λ / Λ→0; construct `a∈{0,n}` points |
| Status | **negative-coverage** — no negative `Sgap`; min overall `Sgap=.0244143935` at p1 (u1); min `Λ=.1296203690` at p* (n3,s=.6); all points satisfy `Sgap≥κ μ`; no face point with Λ→0 found |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_sgap_search.py`, `outputs/01_sgap_search.json` |

---

## 0. Definitions / verified support bound

`q(x,y)=p_xp_yW_xy/m`, `a=#{i:x_i~y_i}`, `q_a=Pr_q[a]`, `μ=E_q[a]=nΛ`.
Conditional on `X=x,a`, `Y` lies in a set of size `C(n,a)2^a`, so
`H(Y|X)≥E[L(a)]` with `L(a)=log C(n,a)+a ln2`. Define
`Sgap=E[L(a)]−μln(1/s)=E[L(a)]−nΛln(1/s)`. Since `log C(n,a)≥0`,
`L(a)≥a ln2`, hence `Sgap≥μ(ln2−ln(1/s))=κ μ`, equality iff `a∈{0,n}` a.s.
Verified on all 80 tested points: `all_Sgap_ge_kappa_mu=true`. No negative
`Sgap` (`any_Sgap_le_0=false`).

## 1. Key values

| point | n | s | a-distribution `q_a` | μ | Λ | `E L(a)` | target `μln(1/s)` | **Sgap** | Sgap/n |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| p1 | 1 | u1 | [.765887,.234113] | .234113 | .234113 | .162275 | .137860 | **+.02441439** | +.02441439 |
| p2 | 2 | u1 | [.6953,.2212,.0834] | .388068 | .194034 | .422346 | .228519 | +.19382736 | +.09691368 |
| p1² | 2 | u1 | [.5866,.3586,.0548] | .468226 | .234113 | .573118 | .275721 | +.29739719 | +.14869860 |
| p1³ | 3 | u1 | [.4493,.4120,.1259,.0128] | .702340 | .234113 | 1.077782 | .413581 | +.66420057 | +.22140019 |
| p1⊗p2 | 3 | u1 | [.5326,.3322,.1157,.0195] | .622181 | .207394 | .923353 | .366379 | +.55697400 | +.18565800 |
| H n3 u1 | 3 | u1 | [.745251,0,0,.254749] | .764248 | .254749 | .529736 | .450037 | +.07969927 | +.02656642 |
| uniform n1 | 1 | u1 | [.474,.526] | .526048 | .526048 | .364628 | .309770 | +.05485864 | +.05485864 |
| uniform n2 | 2 | u1 | [.2246,.4986,.2767] | 1.052095 | .526048 | 1.074890 | .619539 | +.45535031 | +.22767515 |
| uniform n3 | 3 | u1 | [.1065,.3545,.3935,.1456] | 1.578143 | .526048 | 1.914442 | .929309 | +.98629901 | +.32876634 |
| p1⁴ | 4 | u1 | convolution | .936453 | .234113 | 1.632449 | .551442 | +1.08100667 | +.27025167 |
| p2² | 4 | u1 | convolution | .776136 | .194034 | — | — | +.85419592 | +.21354898 |
| Hdef n3 s=.6 | 3 | .6 | [.698324,0,0,.301676] | .905028 | .301676 | .627318 | .462311 | +.16500610 | +.05500203 |
| n2 S20 s=.6 | 2 | .6 | [.753303,.193585,.053112] | .299809 | .149904 | .341994 | .153150 | +.18884449 | +.09442224 |
| S62 s=.6 | 3 | .6 | see JSON | .504709 | .168236 | — | — | +.34361177 | +.11453726 |
| S65 s=.6 | 3 | .6 | see JSON | .525595 | .175198 | — | — | +.35872441 | +.11957480 |
| p* s=.6 | 3 | .6 | see JSON | .388861 | .129620 | — | — | +.38322823 | +.12774274 |

- **Minimum `Sgap` overall:** p1 (u1) `+.0244143935` (matches lead `.02442`).
  H u1 `+.07969927`, p* `+.38322823`, S62 `+.34361177`, S65 `+.35872441`.
- **Minimum `Sgap` per (n,s):** n1 u1 p1 `.02441439`; n2 u1 `n2_LP_13`
  `.13786497`; n3 u1 H `.07969927`; n2 s=.6 S20 `.18884449`; n3 s=.6 Hdef
  `.16500610` (all positive).
- **Minimum `Λ` overall:** p* n3 s=.6 `Λ=.1296203690` (μ=.3888611), then
  n2 S20 s=.6 `.14990438`, S62 `.16823648`, S65 `.17519844`, p2² `.19403411`.
  u1-face min Λ among tested: n1 `.234113` (p1), n2 `.194034` (p2), n3
  `.207394` (p1⊗p2); n4 products `.194034` (p2²); all > .1296. No Λ→0 found.
- **Equality `a∈{0,n}` points:** p1 n1, uniform n1 (trivially a∈{0,1}),
  H n3 u1, Hdef n3 s=.6. H and Hdef have `q_a` supported on `{0,3}` exactly;
  their `Sgap=κμ` is positive (`+.07969927`, `+.16500610`). H/Hdef are the
  a∈{0,n} extremal constructions; codes/crystals at s<1 are not global
  minimizers and were not treated as candidates.

## 2. Coverage

`scripts/01_sgap_search.py` evaluated **80 points**:
- u1: p1,p2,p1²,p1³,p1⊗p2,uniform n1-3,H n3; products p1⁴,p2²,p1²⊗p2 via
  q_a convolution; 30 n2 LP vertices; 15 n3 LP vertices; 10 n2 random convex
  mixtures; 8 n3 random convex mixtures.
- s=.6: p*, n2 S20, S62, S65, Hdef.
- S62/S65 reconstructed by solving `W_SS p=m1` on known supports; p*/S20 from
  stored phase9/phase0 distributions. All values positive.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase15/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_sgap_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_sgap_search.py` → `outputs/01_sgap_search.json` | a-distribution, μ/Λ, Sgap, κμ check for 80 points; min Sgap/Λ summaries |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

## 4. Handoff to `c7-pod-e`

- **No negative Sgap:** 80 tested points all positive; `all_Sgap_ge_kappa_mu=true`.
- **Minimum Sgap:** p1 u1 `+.0244143935`; H u1 `+.07969927`; s=.6 p* `.38322823`,
  S62 `.34361177`, S65 `.35872441`; n2 S20 `.18884449`.
- **Minimum Λ:** p* n3 s=.6 `.1296203690`; n2 S20 `.14990438`; S62 `.16823648`;
  S65 `.17519844`; u1-face min p2 n2 `.19403411`; no face point with Λ→0 in
  tested LP/mixture families. Equality `a∈{0,n}` points H/Hdef (and n1 points)
  have positive `Sgap=κμ`; no negative Λ/Sgap counterexample.
- Support bound `Sgap≥κμ>0` reduces a uniform positive gap to a uniform lower
  bound `Λ_n≥Λ0>0` (or interior-a `log C` extras), still unproved. No
  unconditional Theta claim; EOH out of scope; corridor unchanged.
