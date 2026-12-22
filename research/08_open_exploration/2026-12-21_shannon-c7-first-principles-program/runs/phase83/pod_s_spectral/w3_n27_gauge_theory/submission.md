# W3 Phase-83 submission to `c7-pod-s` (partial/frozen on stop)

**Worker:** `c7-s-w3` (timeline solve-phase83, tree-6be26c8968d658d3). **Scope:** only `runs/phase83/pod_s_spectral/w3_n27_gauge_theory/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel D MITM/hitting; no D-slicing.

## Baseline
K27 current; canonical pivots[0,1,2,3,4,7,11,21,24],free18,degrees162,rank9,hitting theorem40,353,606 bad0(base full chunked pass4.2s),signstab4/orbit33,554,432,MI21|6=0,MI24|3=1ln7(other cuts positive table in JSON).
Full D84931,Z14.101930717569086,Ea9.265642064456992,target5.456190130131173,Cfull.00649848684621476,**Rphi1.2437452145094783,R2.7755337971462559,RJ.562059886741948,Rfull−.42000420806011984,gap.468211417363222,per.046064637574,b* margin1.191346924111219,Iq26.923880834530397,ratio21.647424665789714.**

## Gauge/probes completed before freeze
- **rowGL1 exact:** full MITM+hit D84931,Rphi1.2437452145094792,R2.7755337971462568,Rfull−.42000420806011896,10.36s — tie/no lower.
- **sign1 exact:** D84931,Rphi1.2437452145094783,R2.7755337971462568,7.42s — tie/no lower.
- **perm2 order-only:** Rphi1.932927282,1.6631302 >base (R2/RJ not captured).
- **non± scalings4:** 0/4 hit-pass (col14×4,col10×3,col17×3,col12×4).
- **replace n6 cols21–26 (6):**1 pass/5 fail; valid col24,Rphi1.636879256539,R2 1.102760898416,7.55s — worse.
- **replace n21 cols0–20 (6):**0 pass/6 fail.
- **shears trials0–4 (5):**3 pass/2 fail; valid:
  dst26/src12/c6,Rphi1.380584146915,R2.818723556854,6.07s;
  dst14/src20/c3,Rphi1.560233257376,R2 1.022313794581,5.70s;
  dst14/src0/c1,Rphi1.471768470996,R2.904698815515,9.22s;
  invalid dst7/src14/c5,dst9/src18/c5. All valid worse Rphi; none lower.
- Stopped during shear5; D of valid structural candidates not captured in log before freeze (only Rphi/R2/sec); rowGL/sign D84931 confirmed. Total completed full/gauge tests counted in outputs JSON.

## Bounds/guidance
Rphi≥R2 strict gap.468211417363; no Rphi≤0; below n9 needs.814062423360(~65.4%) cut; no theorem/no evidence/no all-n; no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954`.
Only structural moves outside rowGL/sign/perm can lower; hitting filter (non±0/4,n210/6,n6 1/6,shears3/5); full40M hit valid~4.2s,D MITM+stats~6–10s. No lower candidate; seek structured n21↔n6 shears/multi-column hitting-preserving/nonproduct; improve n21 M best per.045090373 or n6 weakest partner. R2/RJ captured valid all>base; no R2 lower.

## Files
README.md,submission.md/json,scripts/01_n27_gauge.py,outputs/01_n27_gauge.json.
