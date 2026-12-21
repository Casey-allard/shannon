# c7-e-w2 — Phase 20: corrected mixture R_full/R_rep and Bellman roots at cH

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-129`) |
| Target | n6 H×H and non-product mixture `0.8H×H+0.2H2×H2` R_full/R_rep and Bellman harmonic roots at cH |
| Status | **corrected / negative-coverage** — mixture `R_full=.403201620267`, `R_rep=.502365052926`; roots at `cH=.0270837370`: B `.786078`, A `.711868` (both <1); H×H roots exactly1; no root>1; no counterexample; prior lower-cap claim retracted, cH restored |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/02_mixture_rep_potential.py`, `scripts/03_corrected_multipliers.py`, `outputs/02_mixture_rep_potential.json`, `outputs/03_corrected_multipliers.json` |

## 0. Corrected mixture values (raw `W_xy`, `p_y` counted once)

`H2=ker((1,2,4)·x)`, mixture `0.8 H×H + 0.2 H2×H2`:

| quantity | corrected value |
| :--- | ---: |
| `m` | `.000749899526196` |
| `Λ` | `.3415647516815` |
| target `=6Λln(1/u1)` | `1.206808258269` |
| `C_full` | **`.199885639488`** |
| `R_full=−ln C_full−target` | **`.403201620267`** |
| `R_full/n` | **`.067200270044`** |
| `E_q[Z]` | `.181015374163` |
| `R_rep=−ln E Z−target` | **`.502365052926`** |
| `R_rep/n` | `.083727508821` |

The earlier mixture `R_full=.11489899` came from double-counting `p_y` and is
**RETRACTED**. `R_full/n=.06720>cH=.02708374`; the uniform target `cH` is
restored, and no lower-cap reduction is claimed. No point with
`R_full/n<cH` is known; H/H×H attain `R_full/n=cH`.

## 1. Bellman roots at `cH=.0270837370`

Terminal `V(u_n)=1`; backward harmonic recursion `V(u)=ρ^{-3}T V(u)` gives
`V(root)=exp(−R+nc)`; root≤1 iff `R≥nc`.

- H×H n6: `R_full=R_rep=.1625024222`; `root_A=root_B=1.0` saturation.
- Mixture: `root_B=exp(−R_full+6cH)=.7860780446`;
  `root_A=exp(−R_rep+6cH)=.7118681048`; both `<1`.
- No root>1 across tested points; critical c for known set is `cH`
  (attained by H n3 and H×H n6).

## 2. Corrected V=1 / path ratios

- H×H: normalized M `=1.0` saturation; C-path `1.0`; K-path `1.60722`.
- Mixture: normalized M `1.16575283` (C-collision V=1 fails at some prefix),
  C-path `1.35898`, K-path `2.18418`; but `R_full=.40320162>0` and
  `root_B=.78608<1` at cH. This is a V=1 contraction failure only, **not**
  an R_full≤0 counterexample/cycle.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase20/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_mixture_rep_potential.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_corrected_multipliers.py
```

| file | content |
| :--- | :--- |
| `scripts/02_mixture_rep_potential.py` → `outputs/02_mixture_rep_potential.json` | corrected mixture m/C_full/R_full/E Z/R_rep, roots at cH |
| `scripts/03_corrected_multipliers.py` → `outputs/03_corrected_multipliers.json` | corrected H×H/mixture V=1 and path ratios |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- Mixture corrected: `R_full=.403201620267` (`/n=.06720027>cH`),
  `R_rep=.502365052926`; roots at cH B `.786078`, A `.711868`; H×H roots 1.
- cH=.02708374 restored; no lower cap; no root>1; no R_full≤0/cycle
  counterexample; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
