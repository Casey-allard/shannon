# qd-p1-w13 — SEMANTICS proof note for $\alpha^*(C_7^{\boxtimes 2})\le 10$

| Field | Value |
| :--- | :--- |
| Worker | `qd-p1-w13`, Pod 1 (quantum upper $\alpha^*(C_7^{\boxtimes 2})\le10$) |
| Tree / task | `tree-a7e8c2de89848c9d` / `task-35` |
| Campaign | `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/` |
| Status | mathematical proof note + exact-rational convention checks + read-only export semantics check; **no solver certificate claimed** |

## Deliverable

`SEMANTICS_PROOF.md` establishes, for the degree-4 clique-localizer / NPA
m=11 upper-certification problem:

1. **(a)** Exact definition of the CLMW entanglement-assisted independence
   number $\alpha^*(G)$ (ensemble form (E): $H\succeq0$, $\operatorname{Tr}H=1$,
   $A_i^u\succeq0$, $\sum_u A_i^u=H$, $A_i^uA_j^v=0$ for $i\ne j$, $u\simeq_G v$),
   its equivalence with the operational POVM definition, the soundness of the
   tracial moment/localizer constraints (including the clique master block
   $K_i(Q)=L_{(cH+dB)^2}\succeq0$), and the implication: every genuine m=11
   protocol would give a feasible relaxation point with $p=1/(49d)>0$;
   hence no feasible point with $p>0$ implies $\alpha^*\le10$ (and
   $\alpha^*\ge\alpha=10$ classically, so equality 10).
2. **(b)** The exact conic primal/dual pair in CLARABEL standard form
   $\min q^Tx$ s.t. $Ax+s=b$, $s\in K$ (zero cone, nonnegative orthant,
   PSD triangle cones), dual $\max -b^Tz$ s.t. $A^Tz+q=0$, $z\in K$, with
   explicit svec ($\sqrt2$ off-diagonal) and sign conventions; the block
   identity $D-p(x)=\lambda^T(h-Gx)+\sum_k\operatorname{Tr}(Y_kM_k(x))\ge0$
   for $Y_k\succeq0$, $\lambda\ge0$ and stationarity
   $e_p=E^Ty+G^T\lambda-\sum_k\mathcal A_k^*(Y_k)$; what $D\le0$ proves
   (unconditional weak duality) vs what is only assumed for converses
   (conic Farkas closedness / Slater-type conditions); and the equivalence
   between the $t=1$ dual bound ($D=0$) and the normalized homogeneous-cone
   Farkas certificate.
3. **(c)** Why prior max-$p$ runs did not certify $\alpha^*\le10$: $p$ is a
   normalized site moment $\tau(A_a)=1/(49d)$, not $\alpha^*$ or $m$;
   the `threshold=11` margin $11-D$ is bookkeeping; $x=0$ ($p=0$) is always
   feasible, so the only possible dual exclusion is $D=0$ exactly
   ($D=1/49$ excludes nothing and is already implied by $Np\le1$); direct
   feasibility asks $C\cap\{p=1\}=\varnothing$ (equivalently no feasible
   point with $p>0$) and gives a genuine uniform Farkas certificate.
4. **(d)** Symmetry reduction: finite-group averaging lemma ($\Gamma=S_m\times
   \operatorname{Aut}(C_7\boxtimes C_7)$, $|\operatorname{Aut}|=392$),
   exact linear surjection $\pi:V\to\mathbb R^r$ with section $\iota$
   ($\operatorname{ran}\iota=V^\Gamma$, $\pi\circ\iota=\mathrm{id}$),
   feasible-set preservation $P\cap V^\Gamma=\iota(P_{\mathrm{red}})$ (or at
   least $\pi(P)\subseteq P_{\mathrm{red}}$ for soundness), objective
   factorization, and **explicit dual pullback** with multiplicity/copy
   weights and equality multipliers so that the full stationarity and bound
   are verified; keeping/dropping rows must be exact and
   $\Gamma$-invariant.
5. **(e)** A full checklist of what the final certificate package must
   contain (exact field/data hashes, constraint soundness, $x=0$ and
   normalization choice, symmetry/equality reduction + pullback, exact
   $Y\succeq0$ proof (rational LDL^T/Cholesky or SOS), exact stationarity and
   bound, independent exact verifier, negative tests, provenance, and an
   honest "does not prove" list).

## Key semantic findings (gaps flagged to lead)

* **The as-built inhomogeneous m=11 SDP is never infeasible**: verified from
  the prior w06 export (`outputs/exported_m11_semantics_check.json`) that
  $b_{\mathrm{eq}}=0$, $b_{\mathrm{ineq}}\ge0$ with exactly one positive entry
  (`Np<=1`, value 1), all constant PSD blocks vanish except `old:M2_triv` =
  diag(1,0,...,0), and $q=-e_p$; hence $x=0$ is feasible with $p=0$. So no
  Farkas certificate $A^Tz=0$, $b^Tz<0$ can exist for the un-normalized
  system. The correct exclusion statement is "no feasible point with
  $p>0$", equivalently $C\cap\{p=1\}=\varnothing$ in the homogeneous cone
  ($t=\tau(1)$ variable; the only inhomogeneous constants are exactly the
  two entries `M2_triv` top-left 1 and `Np<=1` RHS 1, both replaced by $t$).
* **Only $D=0$ works**: because $x=0\in P$, any dual feasible $z$ with
  $A^Tz=e_p$ has $D=b^Tz\ge0$; a certificate must have $D=0$ exactly.
  $D=1/49$ proves only the trivial $p\le1/49$. Equivalently the
  homogeneous-cone Farkas pair $(z,\nu)$ with $\nu>0$,
  $\mathcal B^Tz+\nu e_p=0$ divides to $z'=z/\nu$ with $A^Tz'=e_p$,
  $b^Tz'=0$.
* **Route A = Route B**: t=1 dual bound with $D=0$ is equivalent to the
  normalized Farkas certificate for $C\cap\{p=1\}$.
* **Numerical status**: lead's SCS diagnostic on the as-built K-lift gives
  $p\approx0.020405\approx1/49$, dual $\approx+0.020405$, min PSD eigenvalue
  $-5.3\times10^{-5}$ after 8828 iterations: numerical evidence only that
  $C\cap\{p=1\}$ is feasible (the K-lift likely cannot exclude m=11 via
  Farkas). Not a proof of feasibility, not an m=11 protocol, and no change
  to $\alpha^*(C_7^{\boxtimes2})\in\{10,11\}$.

## Files

```
qd-p1-w13/
  SEMANTICS_PROOF.md
  README.md
  submission.json
  scripts/farkas_conventions_check.py
  scripts/check_exported_m11_semantics.py
  outputs/farkas_conventions_check.json
  outputs/exported_m11_semantics_check.json
```

## Reproduction (pinned Python, CPU only)

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w13
"$PY" -B -W error scripts/farkas_conventions_check.py        # all_passed = True
"$PY" -B -W error scripts/check_exported_m11_semantics.py    # PASS
```

Read-only source: prior campaign
`2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/`
and the pod-1 lead's `outputs/reduction_summary.json` / `scs_probe.json`
(read-only snapshots). No git, no installs, no protected paths; no
`__pycache__`/`.pyc`/binaries left behind.
