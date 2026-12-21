# SUBTEAM_REPORT — Pod 1f (`spectral_limits`)

**Timeline:** tree `c5f2cc0dd3e255de`, tasks `pod1-limits`, `pod1-transplant`, shared task `task-12`  
**Headcount:** 4 (lead `pod1-limits` + exactly three workers `p1f-w1`, `p1f-w2`, `p1f-w3`)  
**Subteam root:** `runs/round1/pod1_transplant/subteams/spectral_limits/`

## Workers and statuses

| agent | role | status | submission.json | README | script | dir |
|---|---|---|---|---|---|---|
| `pod1-limits` | subteam lead | computer-assisted (exact arithmetic) | yes | yes | yes | `agents/pod1-limits/` |
| `p1f-w1` | worker: primary-source audit of the claimed Nov 2026 flat-vs-contracting spectral-point dichotomy | computer-assisted (exact arithmetic) | yes | yes | yes | `agents/p1f-w1/` |
| `p1f-w2` | worker: Vrana asymptotic spectrum Δ(G,≤) analogue on C7 vs Cbar7 | computer-assisted (exact arithmetic) | yes | yes | yes | `agents/p1f-w2/` |
| `p1f-w3` | worker: spectral graph limits / global-in-d candidate and gate test | refuted | yes | yes | yes | `agents/p1f-w3/` |

## Candidate gate verdicts (current shared gate)

| candidate_id | species | gate_version | gate_passed | failed_checks | verdict | dir |
|---|---|---|---|---|---|---|
| `POD1F-LEAD-THETASHIFT` | species2 | 2026-12-20-v5 | False | gate0.known_lower_bound.C5_sq, gate0.known_lower_bound.C7_x_Cbar7, gate0.known_lower_bound.P3, gate0.known_lower_bound.C4, gate0.known_lower_bound.P6, gate0.known_lower_bound.Pet, gate1.validity.Kbar_2, gate1.validity.Kbar_3, gate1.validity.Kbar_4, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7, gate2.C5, gate3.Cbar7_above_vartheta, complement_duality.C7_Cbar7 | killed: fails the current shared gate | `candidates/POD1F-LEAD-THETASHIFT/` |
| `POD1F-W3-SHIFTRADIUS` | species2 | 2026-12-20-v5 | False | gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.P6, gate0.known_lower_bound.C9 | killed: fails the current shared gate | `candidates/POD1F-W3-SHIFTRADIUS/` |
| `POD1F-W3-SPECTRAL-DECAY` | species1 | 2026-12-20-v5 | False | species1.beats_local_decay.d5, species1.beats_local_decay.d6, species1.beats_local_decay.d7 | killed: fails the current shared gate | `candidates/POD1F-W3-SPECTRAL-DECAY/` |
| `POD1F-W2-complement-reflection` | species2 | 2026-12-20-v5 | False | gate0.known_lower_bound.P6, gate0.known_lower_bound.Pet, gate1.validity.Kbar_2, gate1.validity.Kbar_3, gate1.validity.Kbar_4 | killed: fails the current shared gate | `agents/p1f-w2/failed_candidates/POD1F-W2-complement-reflection/` |

- `POD1F-LEAD-THETASHIFT` extra gate records: `gate_result.json`, `gate_result_v2_failed.json`
- `POD1F-W3-SHIFTRADIUS` extra gate records: `gate_result.json`, `gate_result_v1_pass_loophole.json`

**Provisional survivors (current gate): 0**  
**Killed / failed candidates retained as records:** `POD1F-LEAD-THETASHIFT`, `POD1F-W3-SHIFTRADIUS`, `POD1F-W3-SPECTRAL-DECAY`, `POD1F-W2-complement-reflection`

## Killed ideas (subteam ledger)

- Uniform contraction of the flat Lovasz point phi(G)=vartheta(G)-eps (lead): fails phi(Kbar_m)>=m validity for every eps>0.
- Theta/H_f interpolation phi_t(G)=theta^(1-t) H_f^t (lead, numerical grid t in [-4,4]): t>0 raises C7, t<0 lowers Cbar7; no t passes.
- Shifted spectral-radius point phi(G)=rho(I+A_G) (w3): exactly strong-product multiplicative and passed the historical v1 formal gate, but is invalid: phi(C7)=3<3.258840066218353<=Theta(C7), phi(C7^2)=9<10=alpha(C7^2), phi(P6)=1+2cos(pi/7)=2.80194<3=alpha(P6), phi(C9)=1+2=3<4=alpha(C9). Under gate v5 it fails known-lower-bound checks and is a killed gate-loophole artifact.
- Perron spectral-radius Species-1 margin M(d)=(3^d-1)/7^d=(3/7)^d-7^{-d} (w3): strictly below local-conditioning decay (3/7)^d at d=5,6,7; killed.
- Vrana log-convex interpolation of theta and chi_bar_f (w2): C7 value >= theta always (Gate 3a fails).
- Power family theta^(1-a) chi_bar_f^a (w2): C7<theta iff a<0, then C5<sqrt5, Cbar7<theta_bar, product<7; killed.
- Affine/geometric alpha-theta blends (w2): alpha is not a spectral point; t<1 fails Gate 2 and complement duality; t=1 is theta (strict Gate 3 fails).
- Complement-reflection theta mixture f_t(G)=theta(G)^(1-t) theta(Gbar)^t (w2): t>0 fails Kbar_m validity (m^(1-t)<m), t<=0 fails Gate 3a; killed.
- Gate-only table (w2): a 14-number table (Kbar_2..4=2,3,4; P3=2; C4=2; P6=3; C9=4.36009; Pet=4; C5=sqrt5; C7=3.29; Cbar7=2.13; C5_sq=5; C7_sq=10.82; C7x Cbar7=7) passes all v5 formal checks but is not a multiplicative functional (strictly submultiplicative on C7^2: 10.82<3.29^2=10.8241); not submitted, recorded as gate-calibration caveat.
- Adjacency spectrum / Hoffman-ratio spectral limit (lead): exact spectrum enumeration shows empirical normalized spectral measure -> delta_0, edge density ->0, degree ->infinity; Hoffman bound equals theta only at d=1 and exceeds theta^d for d>=2 with ratio growing ~0.21(7/theta)^d (same on C5); dense graphon collapse is prior art F24-C2, not claimed new.

## VP ≠ VNP primary-source verifiability (from `p1f-w1`)

- **primary_text_verified:** True
- **claimed_phrase_in_any_primary_text:** False
- **claimed_phrase_note:** No primary text contains 'flat-vs-contracting', 'flat vs contracting' or 'contracting spectral point'. The words 'flat' and 'contracting' as names of two hypotheses occur in Anthropic's 'VP != VNP over every field' (Definition 2.1 / D.1, Theorem 2.2 / D.2). OpenAI's VP!=VNP paper uses a different hinge ('strict shortening'), and OpenAI's Euclidean-geometry paper proves spectral flats exist in every dimension ('spectral flat' is its term). The 'flat-vs-contracting spectral-point dichotomy' is a secondary repository gloss.
- **nov2026_vp_vnp_primary_exists:** True
- **openai_vp_vnp_paper:** VP and VNP are different, OpenAI, November 23 2026 edition; build/Paper.tex at commit 3344da59991ed94f9ba711217b29c1d760badfa6; theorem: border circuit lower bound exp(Omega((log n)^{5/4})) over every field.
- **anthropic_paper:** VP != VNP over every field, Claude (Anthropic), Hexagon preprint 2611.00954v1, November 23 2026; github.com/anthropics/formal-math commit 11b6c7e3c927df2658f513b6b68ea7f8929c62c5; arXiv id 2611.00954 resolves to a different paper (see audit).
- **openai_euclid_paper:** Euclidean geometry in the asymptotic spectrum of tensors, OpenAI, November 24 2026 edition; build/*.tex at commit 3344da5; Theorem 1.2 (thm:flats) = spectral flat of every positive finite dimension over every field; Theorem 3.1? (thm:geometry) every complete geodesic spectral space is CAT(0).

### Lead's summary of the flat-vs-contracting finding

The claimed Nov 2026 flat-vs-contracting spectral-point dichotomy is **verified primary text**, not rumor: Anthropic's *VP ≠ VNP over every field* (Claude, Anthropic; 70-page PDF with Lean) states the two cases (Definition 2.1 / Definition D.1, Theorem 2.2 / Theorem D.2: at least one of the flat and contracting hypotheses holds over every field), with the flat hypothesis = "all finite subsets of all Euclidean spaces with their metrics are prices" and the contracting hypothesis an inequality on the spectral-point pseudometrics over Mat_mu(F2). The exact hyphenated phrase 'flat-vs-contracting spectral-point dichotomy' is a secondary gloss; Anthropic uses 'flat case' / 'contracting case'. Szeider's Zenodo note 24630107 (28 Nov 2026) proves the flat case holds over every field using OpenAI's spectral-flats theorem (OpenAI, *Euclidean geometry in the asymptotic spectrum of tensors*, 24 Nov 2026, Theorem 1.2), with a Lean-checked combined lower bound using no module of the contracting case; the contracting hypothesis remains open. Anthropic's README states the proof was produced by an AI model and no human mathematician has checked it (Lean formalization supplied). OpenAI's companion *VP and VNP are different* (23 Nov 2026) uses a different hinge (strict shortening vs direct Euclidean-rigidity proof).

### Vrana spectrum analogue

For Vrana's graph spectrum Δ(G,≤) there is no proved flat-vs-contracting theorem: all flat/Hilbert (Lovász θ, θ' = θ⁺ = θ) points equal θ on the minimal poset and cannot bulge C7; the 'contracting' graph analogue would be a non-Hilbert anti-blocking body that breaks the ℓ2-Bessel/PSD certificate (Buckets 3/13/17/20/26/27). All four tested parametric families and the gate-only table are killed. The genuine open target is the Vrana dual-corner missing lemma (map §5 Target (b)) or the flat-spectrum inverse theorem (Target (a)).

## Exact paths

- lead_agent_dir: `agents/pod1-limits/`
- w1_agent_dir: `agents/p1f-w1/`
- w2_agent_dir: `agents/p1f-w2/`
- w3_agent_dir: `agents/p1f-w3/`
- candidates_dir: `candidates/`
- report_json: `SUBTEAM_REPORT.json`
- report_md: `SUBTEAM_REPORT.md`

