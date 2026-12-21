# Submission — c7-pod-s/c7-s-w4, Phase 26 (task-147)

**Scope:** `runs/phase26/pod_s_spectral/w4_equality_theory/` only. Prior dirs read-only.

## Results

- **Crystal equality proved/verified:** independent-set-supported p ⇒ W_SS=I, rows deterministic C_i=1,E=0,target=0,R_J=0; slices independent ⇒R_J=0; weighted-slice equality D=0 for arbitrary positive weights. Verified n1 sets [0],[0,2],[0,2,4] weighted and n2 code {(0,0),(2,2),(4,4)} (EC=[1,1],E=0).
- **P_n excludes crystals:** p∈P_n gives Wp=θ^-n 1>0 all entries; independent support makes Wp zero outside S, contradiction. So crystal equality never lies in face; P_n surplus strict at all known points.
- **n=1:** R_J=−ln(EC1)−E ln(1/u); random search min≈3e-12 only near crystals; uniform .703599. Evidence R_J≥0 with equality iff E=0/independent support; no positive-gap equality found; not proved all p.
- **Arbitrary p counterexample:** outside P_n, explicit random n2 p gives R_J=−.000276158, weighted slices +.000001503, surplus D=−.000277661 (EC .998206/.999991, E .0035328). Universal R_J≥0/slicing false; P_n restriction essential. Saved outputs/arbitrary_p_negative_example.npy.
- **P_n known strict surplus:** H R_J=.081251211/surplus .081251211 (slices R_J=0 nonface); p1² .41/.205; p1³ .615/.205; uniform2 1.407199/.703599; H×H .16250242/.08125121; S62_u1 .173802/.067947. Equality forcing E=0/R_J=0 not proved for arbitrary p; no equality inside P_n; no proof positive surplus; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_equality_theory.py`; `outputs/01_equality_theory.json`, `outputs/arbitrary_p_negative_example.npy`.
