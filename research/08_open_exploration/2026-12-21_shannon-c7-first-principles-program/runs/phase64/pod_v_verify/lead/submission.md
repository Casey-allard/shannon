# c7-pod-v — Phase 64 lead submission

**Answer: Iq/Rphi finite audit only. Exact Iq=H(p)−H(Y|X)=logM−logZ−target=n ln theta(C7)−target (tilted mutual information of uniform Kperp crystal; not ambient uniform MI nor Phase56 `.889492n`); HminusL=logZ exactly.** Known record ratios range17.7057515837–21.4967723645; **worst tested ratio21.6182587211 at D133 adversarial archive crystal** (Rphi `.56409534225409` > newest n12 `.559088` ⇒ NOT lower-Rphi record). C=22 conservative empirical only; no dimension-free boundedness proof/unbounded counterexample. **Positivity of Rphi alone does NOT imply weak TRMI via Iq≤C Rphi:** β=1/8 needs C≤8, but known ratios18–21.62≫8; C≈22 yields only β≈.045 weaker. No weak-TRMI proof/counterexample here; no Rphi≤0/no lower Rphi/no Θ proof/counterexample; corridor unchanged `3.2588407547461085≤Θ(C₇)≤ϑ(C₇)=3.3176672073940954`; NO complete proof. **PodE outputs appeared late (~23:27), after early snapshots; final rootE/w1/w2/w3/w5 outputs were audited.** w1 32 rows/w2 26 crystals/w3 theory/w5 PASS_WITH_CAVEATS agree with PodS/V values; w5 independently reproduces D133 max21.6182587211 and extended range[17.7057515837,21.6182587211]. RootE headline main-crystal range[17.7058,21.4968] is true only for that subset and omits D133 archive outlier—update/qualify with extended max/C_data. Early absence statements superseded; absence was not negative evidence.

## Iq definition and identities

For W_s-tilted joint q(x,y)=p_x p_y W_xy/m: `Iq=2H(p)−H(q_joint)=H(p)−H(Y|X)=E_q[a]ln u+n ln theta=n ln theta−target`. For uniform crystal p on Kperp, M=7^(n−rank),H(p)=logM=(n−rank)ln7,Q row weights u^wt/Z, `H(Y|X)=logZ+target`, `Iq=logM−logZ−target`. **Not** standard ambient-uniform `n ln7−H(X|Y)` nor Phase56 `.889492n` single-coordinate estimate. General coset q: `Iq=logM+H(q)−Σ q_a H(row_a)`. HminusL=`ΣEH−target=logZ` exactly. n9 Z=`2.4159773526158603`; n12 Z=`3.2418318034649185`—distinct. G=`logZ−Rphi=ΣE[−lnC−φ(C)]≥0`; identity `Iq+Rphi+G=H(p)−target`. Products add Iq/Rphi; ratio weighted average cannot exceed best factor.

## Catalog ratios (uniform crystals; finite tested)

| crystal | Iq | Rphi | Iq/Rphi |
|---|---:|---:|---:|
| n3 line | 3.147748615734 | .152490662954 | 20.6422383821 |
| n6 K6min | 6.153053939650 | .296847404341 | 20.7280031749 |
| n9 C0 baseline | 9.143809173184 | .516431574789 | **17.7057515837 MIN** |
| n9 C1 bestRphi | 9.084897059945 | .429682791149 | 21.1432648621 |
| n12 D153 newest | 12.018593493062 | .559088280290 | **21.4967723645** |
| n12 D141 perm | 12.146232673254 | .569253308209 | 21.3371314634 |
| n12 D153 old | 12.015253938750 | .565016543052 | 21.2653135320 |
| n15 new | 15.166342108796 | .711578943243 | 21.3136465782 |
| n18 new | 18.171647432712 | .855935684631 | 21.2301552079 |
| n21 new | 21.103490553006 | .988771071439 | 21.3431512739 |
| n24 D153² | 24.037186986124 | 1.118176560579 | 21.4967723645 |
| **D133 adversarial archive** | **12.194759052224** | **.564095342254** | **21.6182587211 MAX** |

n18 old n9C1² ratio21.1432648621,D141×K6min21.1283588014; n21 old absD141×n9best21.2537416025,old shear21.0677582272; n24 alternatives n15×n9≈21.2494981983,n12×K6²≈21.1008485508,K6⁴≈20.728; old n12²21.3371314634. HminusL/Rphi range1.7080750852(n9C0)–2.1036723232(D153new/n24²). **D149/D171 multiple distinct states/orders:** D149 identity-negative Iq12.076019364812,Rphi.658238108061 ratio18.3459742256; D149 other/nonsemi Iq12.128089007315,Rphi.661998980405 ratio18.3204043606; D149 minR2neg Rphi.643255619926 ratio18.7732823324; D171 identity Iq11.960252160379,Rphi.638258822395 ratio18.7388747961; D171 negative/order Rphi.631184166760 ratio18.9489103026; D171 minRphi Rphi.587187059249 ratio20.3687257271. Pair Iq,Rphi from same state; w3 table labels inconsistent.

## D133 worst-ratio outlier

K identity rows `[[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]]`. From Phase62 `w1_deep_anneal/01_deep_state_b.json` archive, not a new Phase64 search. Independently verified w1/w4/w5: rank4,RREF pivots[0..3],hit all2400 bad0,D133,Z3.241831803464918,Ea3.7298744685886014,target2.196383598737044,Cfull.11183461103109137,H(p)15.567281192442506,H(Y|X)3.372522140218853,lnZ=HminusL1.1761385414818089,**Rphi.56409534225409,R2.34586434164698,RJ.28368175649036,Rfull−.00564941245048,Iq12.194759052223652,G.6120431992277,ratio21.6182587211129**. Higher ratio than D153 by `.12148636`, still below22; **Rphi higher than current record `.559088`, so not a lower-Rphi record**. D143 second ratio21.53945672,Rphi.561071388005,Iq12.085172879. Archive197 valid RREFs scanned: top D133>D143>D153new; no higher. C≥21.6182587 empirical lower bound; C=22 only conservative for tested set. No unbounded sequence/blowup/Rphi→0+/Rphi≤0 found; no unbounded counterexample either.

## Coset/ray status

General coset `Iq=logM+H(q)−Σ q_aH(row_a)`. PodS w2 updated `01_adversarial.json`: C1 search all342 rays×6t=2052evals+104 extra random sparse/Dirichlet+SLSQP=2156evals12.2s max stays vertex21.1432648626; rays≤21.13884. Earlier crash snapshot with empty n9_searches superseded; C0 rays all342×6 best11.85298 lower but full cut not saved. PodS w4 342 single cosets ratios20.7189–20.8112 below base21.14326,Rphi.4365–.4384 above base; random sparse max20.9255661722 at k2 support[33,297] weights[.999473309694,.000526690306],Rphi.4341003556205>base.429682791149,Iq9.0837957169213<vertex; other random low~6–7 at high Rphi1.2–1.39. No q exceeded vertex, no blowup, no lower Rphi. Finite not global proof.

## Boundedness and bridge to weak TRMI

- `H(Y|X)≥Rphi+target`; `Iq≤H(p)−target−Rphi`; `ratio≤(H(p)−target)/Rphi−1`.
- Pure n12 rank4 bound `((8ln7)−target)/Rphi−1≈22.60` vs actual21.4968; mixtures add `H(q)≤3ln7` crude37.29(n12)/39.78(n9); if Rphi≥c n ratio≤ln7/c−1(~40.77 for c.0466 minus target/n). All conditional/upper only.
- **Positivity alone Rphi≥c>0 constant does NOT give dimension-free C:** bound grows with logM/Rphi as n increases if Rphi tiny positive relative n. Need uniform Rphi≥c n or joint control Hq/G/target/rank; unproved. No proof Rphi all-n positive.
- With nΔ=HminusL=logZ and Rphi≤HminusL, `Iq≤C Rphi ⇒ nΔ≥Iq/C`, i.e. β=1/C. **Weak TRMI β=1/8 requires C≤8.** All known/tested ratios18–21.62≫8 ⇒ `Iq≤8Rphi` false on known crystals; no uniform C≤8 bound possible. Would-be uniform C≈22 gives only β≈1/22=.04545, far weaker1/8. Thus Rphi positivity alone does not imply weak TRMI via this bridge; no weak-TRMI proof/counterexample established; no dimension-free C theorem; no Θ proof/counterexample. Corridor unchanged.

## PodE late appearance/audit, doc corrections, counts

- **PodE late outputs (~23:27) after early snapshots audited:** final `pod_e_entropy/PHASE64_RESULTS.md/json`,POD_REPORT,LEDGER,ROSTER,w1 32-row catalog,w2 26-crystal catalog,w3 theory,w5 PTC report present (43 files). PodV w2/w3/w4/w5 early snapshots correctly saw only brief+probe_kkt.py; superseded—not negative evidence.
- PodE w1/w2/w3/w5 values agree PodS/V within rounding; HminusL=logZ exact. **PodE w5 final status PASS_WITH_CAVEATS** independently re-evaluated 16 factors and reproduces D133 ratio21.6182587211/D14321.53945672; extended range[17.7057515837,21.6182587211],C_data21.6182587. RootE headline range[17.7058,21.4968]/C_data21.4968 covers known main crystals only and omits D133 archive outlier—must be qualified or updated; C=22 still conservative for tested finite set. PodE rootE says w4 docs missing and w1/w2/w5 docs absent—no invented completion; outputs used as receipts only. PodE theory agrees positivity alone insufficient; β=1/C, observed β1/8 fails on exact minimizers (8HminusL<Iq). Specific negative-R2 witnesses labeled correctly in PodE w1/w2: D171_R2neg R2−.091654324888,Rphi.631184166760,RJ−.154220326134,Rfull−.200704186987,Iq11.960252160379,ratio18.9489103026; D149_R2neg R2−.012314902275,Rphi.658238108061,RJ−.053207557049,Rfull−.096185111771,Iq12.076019364813,ratio18.3459742256. These are not the most-negative D149 DP-order−.098152577055/Rphi+.643255619926. RootE sentence “R2 can be negative (D171−.091654,D149−.012315)” is consistent with its named rows.
- PodS w3 README/labels: its `records['Hp']` is actually H(Y|X)=logZ+target (n9C1 2.590563834387357), not H(p)=logM11.675460894331879; its bounds use correct H(p), naming only. Its D149/D171 ratios mispaired; w5 flags; use w1 state table above. w3 claimed C≈21.5 invalidated by D13321.618; w2 thresholds/root tables max only vertices21.4968 omitted D133; rootS final includes D133. w3 PodV earlier cleanup snapshot superseded by final files present.
- C=22 plausible/conservative finite only; no proof. No Rphi≤0/no lower Rphi/no new negative R2/no weak-TRMI proof/no Θ.

**Ledger:** **29 counted candidate entries, 0 solution claims** =5 lead-curated + w2 7 + w3 5 (+3 errata notes not counted by builder) + w4 6 + w5 6; w1 final audits in P64-W1-REPRO. Classes `VALID_FRAGMENT=17, OPEN=2, CONDITIONAL=2, REFUTED=2, PRIOR_ART=2, OTHER=1, OVERCLAIM=2, PROVED_FRAGMENT=1`. w1 final245 files manifest `8e415faf8a53f152321b98f5860bf12f31e5431a604d44377526d2ad76b35e96` (240 hashed files;submission.json76705 bytes); w2 7,w3 5 candidates+3 errata,w4 6,w5 6. All five PodV dirs complete/JSON validated/README/submission present; Pods E/S/V only; no PodV pycache; no npy from us.

**Status:** Finite observed Iq/Rphi range[17.7057515837,21.6182587211], max D133 outlier (not Rphi record). C=22 empirical only; no dimension-free boundedness proof/no unbounded counterexample. Positivity alone no dimension-free C/no weak TRMI bridge at β=1/8 (needs C≤8); uniform C~22 only weaker β~.045; no weak-TRMI proof/counterexample/no Θ; corridor unchanged; **NO complete proof.** Records unchanged: n12 newest `.5590882802896151`;n15 `.7115789432432664`;n18 `.855935684630974`;n21 `.98877107143875`;n24 n12² `1.11817656057923`. Rphi actual positive sole live/unproved; R2 positivity dead finite; HminusL positive. No global/all-n proof.

