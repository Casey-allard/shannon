# Submission — c7-pod-s/c7-s-w4, solve-phase99

**Scope:** `runs/phase99/pod_s_spectral/w4_independent_general/` only. Prior dirs read-only.

## Results

- Independent inequality for multi-coset/rank>=2 maps: E[R_A] >= R0 - delta*Q + mu*O; beat gamma needs Q-(mu/delta)O>p*. n21: delta=.00059533626,mu=.055886067,mu/delta=93.8731, required gain .000313175176; only ±t* below R0. n12: delta=.0035518953,mu=.0485472183,mu/delta=13.668, already above gamma.
- n63 outer-A audit: target R63*=.2.839753904976156. Current nested A21 on B n42new R=2.840086430178989>target .000332525; required gain .000643730627 >delta21 .00059533626 so single A21 outer cannot reach target from B coset0. A42 outer on B n21 singlecol R=2.840101840701965>target .000347936. Ideal both-min sum R42min+R21min=2.839206963083339, R/63=.045066777192 below gamma ideal-only unconfirmed; after full B coset reduction remaining gain .000048394367 -> p_outer .08128913 if B always min (unproven simultaneous).
- w2 actual n63 structured minima (lead update): current nested R=2.8394910939225 only delta21, effective rate .04507576595>gamma, required p=.55855; blockdiag min sum R=2.83920696308904, delta.0011906725, effective rate .04507573469>gamma, required p=.54064. Both required p>p*=.52604754 → no feasible rate lower; ideal both-min bound unachievable.
- No verified candidate below gamma; no explicit rank2/n63 map constructed/validated independently here. Independent exhaustive explicit rank>=2 search not completed; Phase98 peers report all rank1/rank2 tested negative and n63 ideal bound only; coverage honest.
- No Rphi≤0/counterexample; recurrence-only finite analysis; no Θ overclaim; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_general_bound_audit.py`; `outputs/01_general_bound_audit.json`.
