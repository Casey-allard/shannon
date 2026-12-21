# Submission — c7-pod-s/c7-s-w4, Phase 13 (task-110)

**Scope:** `runs/phase13/pod_s_spectral/w4_lift_2d/` only. Prior dirs read-only.

## Results

- **General lift equality proved** for `H≤F7^m`, dim d, `H∩D_m={0}`, `|H|=7^d`, Q_H=Cay(F7^m/H,S distinct D_m cosets). Even if π noninjective: preimage of independent set in Q_H^n is independent; H^n-invariant independent set descends (adjacent cosets have reps differing in D_m^n; translate by H^n). Thus `α^H(C7^{mn})=|H|^n α(Q_H^n)`, `Θ(C7)^m≥|H|Θ(Q_H)`. If `θ(Q_H)=θ(C7)^m/|H|` and `Θ(Q_H)=θ(Q_H)` then `θ(C7)^m/|H|=Θ(Q_H)≤Θ(C7)^m/|H|≤θ(C7)^m/|H|`, so Θ(C7)=θ. Contrapositive: Θ(C7)<θ ⇒ all target quotients strict. **Necessary target:** θ(Q_H)=θ(C7)^m/|H|.
- Targets: m5,d1 `θ^5/7=57.4203797859`; m6,d2 `θ^6/49=27.2145301502=θ(Q3)^2`, sqrt5.2167547527.
- Structured m6 screens:
  - H3⊕H3, basis (1,2,3,0,0,0),(0,0,0,1,2,3): H∩D6=0, 2401 vertices, |S|=729, degree728, Q=Q3⊠Q3, theta=target. Known α(Q3²)=21 exact ⇒ α(Q_H)=21, ratio21/27.21453=.7716 (22 would .8084). Low; theta-tightness open.
  - H2⊕H4: H2=<1,2> (Q2=K7 θ=α=1), H4=<0,1,2,3> (θ=17.30745617, α≥14); H∩D6=0, 2401 vertices, |S|=567, degree566; theta=17.307<target27.2145, α≥14; not target-tight.
  - H4_dim2⊕0², H4_dim2 basis (1,0,0,2),(1,1,2,0): H∩D4=0, F7⁴/H gives49 vertices, |S|=49, degree48 ⇒ K49 (θ=α=1). Embedded F7⁶: H∩D6=0, 2401 vertices, |S|=441, degree440; Q=K49⊠C7², θ=θ(C7²)=11.0069<target, α=α(C7²)=10, **α/θ=.9085** close1 but theta far below required target; not promising.
- m5 example line H=<1,0,0,0,2> avoids D5; quotient vertices2401, |S|=189, degree188 (no alpha/theta computed).
- Assessment: only direct sum H3⊕H3 found with correct theta target; finite α/θ low (.77-.81). Close-α/θ structured quotient K49⊠C7² fails theta target. No promising 2D quotient/theta-tightness proof; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_structured_2d.py`; `outputs/01_structured_2d.json`.
