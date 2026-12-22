# c7-v-w2 — Phase 64 audit: Iq exact prior formula `Iq=n ln theta-target=E_q[a] ln u+n ln theta` (NOT standard MI); independent known additive catalog Iq/Rphi `20.642238382`–`21.496772365`, HL/Rphi `1.928214028`–`2.103672323`; known ratios `18–21.62` all >8, so weak TRMI beta=1/8 needs C<=8 and empirical C~22 gives only beta~.045; **Pod E no outputs at snapshot, no PodE audit possible**; no proof/no Theta

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-253; tree-6be26c8968d658d3). **Status:** FINAL at closing snapshot. Audited Iq definition/prior formulas and computed independent known crystal catalog; Pod E outputs absent through 23:25:54, so no PodE claims audited. PodS D133/ratio-table items reported by lead/w5 and labeled as such.

## Bottom line
**No complete proof/counterexample for Theta(C7); corridor unchanged `3.2588407547461085<=Theta<=3.3176672073940954`; no unconditional Theta.** **Iq prior exact definition:** in phase60 c7-v-w1 `shannon_calib/entropy.py`, `Iq=2Hp-Hq` for the channel `q(x,y)∝p_x p_y s^{a}/m`; equivalently in weak-TRMI linear-K scripts **`Iq=E_q[a] ln u + n ln theta = n ln theta - target = 2Hp-Hq`**, with `u=.5549581320873712`, `ln(1/u)=.5888626057616796`, `theta=3.3176672073940954`, `ln theta=1.199261887580058`, `target=Ea ln(1/u)`. This is **NOT standard mutual information `I(X;Y)=n ln7-H(X|Y)`**; label explicitly. n3 check Iq=3.147748615734 (Iq/n1.049249538578) matches prior weak-TRMI audit.

**Independent known additive catalog (Iq=n ln theta-target; verified phase63 values; H-L from prior exact values):**
| n | Iq | Iq/n | Rphi | Iq/Rphi | H-L | (H-L)/Rphi |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 line | 3.147748615734 | 1.049249538578 | .152490662954 | **20.642238382** | .294034635370 | 1.928214028 |
| 6 K6min | 6.153053939650 | 1.025508989942 | .296847404341 | **20.728003175** | .588069270741 | 1.981049058 |
| 9 C1 | 9.084897059945 | 1.009433006661 | .429682791149 | **21.143264862** | .882103906111 | 2.052918861 |
| 12 newest D153 | 12.018593493062 | 1.001549457755 | .559088280290 | **21.496772365** | 1.176138541482 | 2.103672323 |
| 15 D153×line | 15.166342108796 | 1.011089473920 | .711578943243 | **21.313646578** | 1.470173176852 | 2.066071784 |
| 18 D153×K6min | 18.171647432712 | 1.009535968484 | .855935684631 | **21.230155208** | 1.764207812223 | 2.061145299 |
| 21 D153×C1 | 21.103490553006 | 1.004928121572 | .988771071439 | **21.343151274** | 2.058242447593 | 2.081616774 |
| 24 D153^2 | 24.037186986124 | 1.001549457755 | 1.118176560579 | **21.496772365** | 2.352277082964 | 2.103672323 |

Ratios are finite **20.642–21.497** on this known additive catalog; n12 and n24 equal because product scales Iq and Rphi additively. H-L/Rphi is 1.928–2.104. **Finite catalog only:** no dimension-free universal upper C is proved and no unbounded counterexample is observed; do not infer either.

**Bridge to weak TRMI:** `beta=1/8` weak TRMI is `Delta >= (1/8) Iq/n`. If one had `Rphi <= n Delta` and a dimension-free `Iq <= C Rphi`, then `Delta >= Iq/(C n)` gives `beta=1/C`; **beta=1/8 requires C<=8**. My independent ratios 20.64–21.50 and lead-reported known/PodS ratios 18–21.62 are all >8; empirical **C~22 gives only beta~1/C~.045**, weaker than 1/8. So finite-catalog `Iq<=C Rphi` with C~22 cannot prove weak TRMI at beta=1/8; no dimension-free C<=8 (or any dimension-free C) is proved; positivity of Rphi alone does not imply weak TRMI without such a uniform bound (and the Rphi<=nDelta relation). No weak-TRMI proof/no Theta.

**Pod E status:** at final snapshot 23:25:54 `runs/phase64/pod_e_entropy/` contains only `PHASE64_BRIEF.md` and member directories; only member file found is `members/c7-e-w5/scripts/probe_kkt.py`. **No outputs, no member README/submission, no root PHASE64_RESULTS/LEDGER/ROSTER/POD_REPORT.** Thus no PodE catalog/Iq/bound/TRMI/Theta claims were delivered to accept or refute; no PodE audit possible in this snapshot (absence is not negative mathematical evidence); warn root not to attribute our independent catalog to PodE. Pod A absent.

**PodS as reported by lead/w5 (not independently recomputed by me in closing snapshot):** PodS full final present; **D133 validated w1/w4/w5**; known Iq/Rphi ratios **18–21.62**; w5 flags PodS w3 README D149/D171 ratio table **WRONG**; authoritative w1/w4; correct D149 Iq `12.128089`/Rphi `.658238` gives ratio ~18.425 (lead caveat: alternate minRphi `.6065` gives another ratio; ratios vary by chosen crystal/order—use w1/w4); D171 table not authoritative; w2 thresholds omitted D133. Do not use PodS w3 README ratio table. These do not change bridge conclusion (ratios >8; C~22 only beta~.045; no beta=1/8 proof).

**Claim hygiene:** no proof/counterexample/Theta; no Rphi<=0/no new negative R2 at known records/no weak-TRMI beta1/8 proof; Rphi positive sole live relaxation/unproved; R2 positivity already refuted elsewhere; H-L positive; conditional only; no unconditional Theta; alpha(C7^4)=108 never upper; corridor unchanged. Phase63 new additive records remain n15 `.711578943243` D459 rank5, n18 `.855935684630992` D1683 rank6, n21 `.988771071438737` D6273 rank7, n24 best D153^2 `1.118176560579324` D23409 rank8; phase62 no lower than `.559088`; phase61 newest D153 `.559088`.

## Receipts
`submission.json` (8 entries; 6 doc issues); `submission.md`; carried independent scripts `3200_tensor_indep.py`/outputs receipt from phase63 copied; `outputs/phase64_poll.log`; snapshot. No PodE output files existed to copy.
