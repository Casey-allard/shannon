# p6-w19 — Species-2 functional definition / axiom consistency audit panel

**Pod 6 (adversarial red-team), Round 1, worker p6-w19.**  
**Status:** audit + explicit gate-loophole witnesses (exact decimal tables confirmed by black-box shared verifier). Not a candidate and not a new upper bound on \(\Theta(C_7)\).

## Artifacts

| File | Purpose |
|---|---|
| `axiom_panel.py` | Importable library + CLI. Given a species-2 nine-value table and optional manifest claim/definitions text, audits all consistency relations by tier. Does not import or execute candidate evaluators. |
| `script.py` | Deterministic probe driver: runs 15 synthetic tables (8 gate-passing, 7 gate-failing controls) through `axiom_panel` and through `checks/verify_candidate.py` as a black-box subprocess in tempdirs; emits the JSON report. |
| `output.json` | Exact captured stdout of `script.py` (includes every probe value, shared-verifier outcome, violation details, window table, manifest-lint examples, summary). |
| `vrana_axiom_checklist.md` | Template of the five Vrana axioms from map §5 Target (b) with the evidence required at sync to certify a candidate as a real functional/corner family rather than nine numbers. |
| `README.md` | This file. |
| `submission.json` | Machine-readable submission record. |

### Reproduce

From the repository root (contains `lakefile.toml`):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
D="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w19"
python3 -B -W error "$D/script.py" > "$D/output.json"   # exit 0
python3 -B -W error "$D/axiom_panel.py" --output candidate/output.json --manifest candidate/manifest.json
python3 -B -W error "$D/axiom_panel.py" --window-c7 3.31 --window-c7 3.25884
```

`script.py` exits 0 iff every probe's black-box shared-verifier outcome matches its expectation **and** the panel's independent gate replica agrees with the shared verifier on `passed`, `failed_checks`, and echoed values. On this run: **15/15 probes agree, 15/15 expected outcomes matched.**

## What `axiom_panel.py` checks (logical tiers)

Each check is tagged with one of five tiers (`tier` field) and a `binding` flag. The classification of a table is the most severe tier with a violation.

### 1. `GATE` — literally enforced by `checks/verify_candidate.py`

Check IDs mirror the shared verifier: `gate1.validity.Kbar_{2,3,4}` (\(\ge m-10^{-12}\)), `gate1.submultiplicative.{C5_sq,C7_sq,C7_x_Cbar7}` (\(\le\) product \(+10^{-12}\)), `gate2.C5` (\(\ge\sqrt5-10^{-12}\)), `gate3.C7_below_vartheta` (strict \(<\vartheta(C_7)\)), `gate3.Cbar7_above_vartheta` (strict \(>7/\vartheta(C_7)=1+\sec(\pi/7)\)), `complement_duality.C7_Cbar7` (\(\ge7-10^{-9}\)), plus `output.values_present` / `output.values_finite`. Written from COMMON_BRIEF/map spec, not imported from the shared verifier.

### 2. `PROVED_NECESSARY` — valid upper bound on \(\Theta\) + certified anchors (NOT checked by gate)

For any genuine upper bound \(\phi\ge\Theta\ge\alpha\):

- \(\phi(C_7)\ge3.258840066218353\) (Lean-certified lower bound; map header line 4) and \(\ge3.2588407547461085\) (independently audited \(d=700\) checkpoint).
- \(\phi(C_5^{\boxtimes2})\ge\alpha(C_5^{\boxtimes2})=5\) (Shannon 1956).
- \(\phi(C_7^{\boxtimes2})\ge\alpha(C_7^{\boxtimes2})=10\) (map Bucket 19).
- \(\phi(C_7\boxtimes\overline{C_7})\ge7\) because the diagonal \(\{(i,i)\}\) is an independent set in \(C_7\boxtimes\overline{C_7}\) (distinct diagonal vertices would need adjacency in both \(C_7\) and its complement).
- Conditional: if \(\phi(C_5)=\sqrt5\), then \(5\le\phi(C_5^{\boxtimes2})\le\phi(C_5)^2=5\), so \(\phi(C_5^{\boxtimes2})=5\).

Submultiplicativity itself yields only **upper** bounds on the three product entries; no lower relation is derivable from it. The lower bounds above come from validity \(\phi\ge\alpha\), which the nine-number gate does not enforce. Iterating submultiplicativity gives only \(\phi(G^{\boxtimes k})\le\phi(G)^k\) (e.g. \(\phi(C_7^{\boxtimes3})\le\phi(C_7)^3\)); it adds no table-level constraint. Complement duality at \(n=2\) (\(\phi(C_7^{\boxtimes2})\phi(\overline{C_7}^{\boxtimes2})\ge49\), \(\phi(C_5^{\boxtimes2})\phi(\overline{C_5}^{\boxtimes2})\ge25\)) cannot be checked from the nine keys because \(\overline{C_7}^{\boxtimes2}\) and \(\overline{C_5}^{\boxtimes2}\) are untabled — flagged as a gate coverage gap.

### 3. `VRANA_CONDITIONAL` — exact consequences of the full Vrana axioms S1–S4

- \(\phi(\overline{K_m})=m\) exactly for \(m=2,3,4\) (S1 additivity + S4 \(\phi(K_1)=1\)). The gate only requires \(\ge m\).
- Exact strong-product multiplicativity \(\phi(G\boxtimes H)=\phi(G)\phi(H)\) at the three tabulated products (S2). The gate only requires \(\le\).
- \(\phi(\overline{C_7})\le\overline{\chi}_f(\overline{C_7})=7/3\) (Vrana: fractional clique cover is the maximum spectral point; prior audit `notes/theory_audit.md` lines 69–71 / §3.4 constraint 3).

These are proved for genuine Vrana spectral points (conditional on the cited Vrana axioms/theorems being valid), but **not implied by the nine-number gate**. Gate-allowed slack is not an error under the gate's weak axioms; it means the table is not an exact spectral point.

### 4. `MAP_STATED_NEEDS_VRANA_AUDIT` — quote map §4 lines 80 and 83

- `map.cohom_order.Cbar7_le_C5`: \(\phi(\overline{C_7})\le\phi(C_5)\).
- `map.cohom_order.C5_le_C7`: \(\phi(C_5)\le\phi(C_7)\).
- `map.squeeze.C5_le_2p5`: \(\phi(C_5)\le2.5\).
- `map.squeeze.Cbar7_ge_7_over_C7`: \(\phi(\overline{C_7})\ge7/\phi(C_7)\) (equivalent to the gate's complement-duality check; listed for completeness of the squeeze).

The map line 80 quote is *"all exact co-homomorphisms (\(\overline{C_7}\le C_5\le C_7\), etc.)"*; line 83 is *"\(7/\phi(C_7)\le\phi(\overline{C_7})\le\phi(C_5)\le2.5\)."* We mark these **MAP-STATED**, not re-proved: they rely on the map's Vrana/exp90 application and need a Vrana validity audit at sync. The prior audit (`curvature-asymmetry/notes/theory_audit.md` lines 43–48) confirms the co-order direction: in Vrana's co-order \(\overline{C_7}\le C_5\) comes from a homomorphism \(C_7\to C_5\) and \(C_5\le C_7\) from \(C_5\to\overline{C_7}\) (5-cycle \(0,2,5,1,4\)); an ordinary homomorphism \(C_7\to C_5\) exists and must **not** be used to infer \(\phi(C_7)\le\phi(C_5)\).

**On \(\phi(C_5)\le2.5\) (explicitly discussed because it is easy to mis-derive):** it is **not** proved from \(\alpha(C_5)=2\). Independently, \(\alpha\) is a lower anchor (\(\phi\ge\Theta\ge\alpha\)), and using \(\phi(C_5)\le\alpha(C_5)=2\) would contradict Gate 2 (\(\phi(C_5)\ge\sqrt5\approx2.236\)). The upper bound \(2.5\) is the map's Vrana squeeze, backed by \(\overline{\chi}_f(C_5)=5/2\) being the maximum spectral point. It is therefore reported as `MAP_STATED_NEEDS_VRANA_AUDIT`, not as a proved consequence of the gate.

### 5. `HEURISTIC` — non-binding

Product slack magnitudes, \(Kbar_m-m\) slack, \(C_5\) distance from \(\sqrt5\), complement-product excess over 7, and manifest claim/definitions keyword lint. Never a gate failure. The lint warns when definitions do not declare all-graph domain, strong product/\(\boxtimes\), complement, multiplicativity, normalization, co-homomorphism monotonicity, disjoint-union additivity, or a computation/certificate.

## Main findings — which gate-passing tables violate map-stated / necessary constraints

All values below are terminating decimals (exact rationals). Each was run through the unmodified shared verifier `checks/verify_candidate.py` in a fresh tempdir; all eight pass with `passed: true`, exit 0, `failed_checks: []`.

### Gate-passing witnesses in the window \([3.258840066218353,\ \vartheta(C_7))\)

| ID | \(C_5\) | \(C_7\) | \(\overline{C_7}\) | \(C_5^{\boxtimes2}\) | \(C_7^{\boxtimes2}\) | \(C_7\boxtimes\overline{C_7}\) | Violates |
|---|---:|---:|---:|---:|---:|---:|---|
| control | 2.24 | 3.29 | 2.13 | 5.0176 | 10.8241 | 7.0077 | nothing in the checked hard tiers (toy only) |
| **W1** | 2.24 | 3.31 | **2.30** | 5.0176 | 10.9561 | 7.613 | **MAP**: \(C_5<\overline{C_7}\) (`map.cohom_order.Cbar7_le_C5`); map line 80/83 ordering/squeeze |
| **W2** | **2.6** | 3.31 | 2.12 | 6.76 | 10.9561 | 7.0172 | **MAP**: \(C_5>2.5\) (`map.squeeze.C5_le_2p5`); map line 83 squeeze upper bound |
| **W3** | 2.5 | 3.31 | **2.45** | 6.25 | 10.9561 | 8.1095 | **VRANA**: \(\overline{C_7}>7/3\) (`vrana.max_point.Cbar7_le_chi_f_Cbar7`); note it *satisfies* the quoted map squeeze \(2.1148\le2.45\le2.50\le2.5\) |
| **W5** | 2.24 | 3.31 | 2.12 | **4.99** | **9.0** | **6.0** | **PROVED_NECESSARY**: product entries below \(\alpha(C_5^{\boxtimes2})=5\), \(\alpha(C_7^{\boxtimes2})=10\), \(\alpha(C_7\boxtimes\overline{C_7})\ge7\) |
| **W6** | 2.3 | 3.29 | 2.2 | 5.0 | 10.5 | 7.0 | **VRANA**: \(Kbar_2=2.5,Kbar_3=3.5,Kbar_4=4.5\) (not exact \(=m\)) and strict product slack vs \(5.29,10.8241,7.238\); passes every PROVED and MAP check |

**Direct answer to the assignment's questions:**
- Gate-passing table with \(C_5<\overline{C_7}\) (equivalently \(\overline{C_7}>C_5\)): **W1** (also W4 below off-window).
- Gate-passing table with \(C_5>2.5\): **W2** (and W7).
- Gate-passing table with \(C_5>C_7\): **W7** (off-window, \(C_7=3.0,C_5=3.1\)).
- Gate-passing table with \(\overline{C_7}>7/3\): **W3**, **W4**, **W7**.
- Gate-passing table with \(C_7<3.258840066218353\): **W4** (\(C_7=3.0\)), **W7** (\(C_7=3.0\)).
- Gate-passing table with product entries below the proved \(\alpha\) lower bounds: **W5** (and W4, W7 for \(C_7^{\boxtimes2}<10\)).
- Gate-passing table with \(Kbar_m>m\) / strict product slack: **W6** (and W5 for slack).
- **On-window gate-passing tables violating the map line 80/83 ordering/squeeze:** **W1, W2** (plus W3 for the stronger Vrana max-point bound \(\overline{C_7}\le7/3\), which is not literally in the map's printed squeeze). W5/W6 are also on-window but violate proved/Vrana-conditional tiers rather than the quoted squeeze.

### Off-window gate-passing witnesses

| ID | \(C_7\) | \(C_5\) | \(\overline{C_7}\) | \(C_7^{\boxtimes2}\) | Finding |
|---|---:|---:|---:|---:|---|
| **W4** | **3.0** | 2.3 | 2.4 | **9.0** | Passes gate; \(C_7=3.0<3.258840066218353\) (Lean) and \(<3.2588407547461085\) (audited \(d=700\)); also \(C_7^{\boxtimes2}<10\), \(\overline{C_7}>7/3\), \(C_5<\overline{C_7}\). Cannot be a valid upper bound on \(\Theta\). |
| **W7** | **3.0** | **3.1** | 2.4 | **9.0** | Passes gate; \(C_5>C_7\) and \(C_5>2.5\); also below certified \(C_7\) lower bound and \(\overline{C_7}>7/3\). |

### Gate-failing negative controls (all rejected by the shared verifier exactly as predicted)

`control_fail_gate2_C5` (\(\to\) `gate2.C5`), `control_fail_submultiplicative_C5_sq` (\(\to\) `gate1.submultiplicative.C5_sq`), `control_fail_C7_not_below_vartheta` (\(\to\) `gate3.C7_below_vartheta`), `control_fail_Cbar7_and_product` (\(\to\) `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7`), `control_fail_complement_duality_only` (\(\to\) `complement_duality.C7_Cbar7`), `control_fail_Kbar2` (\(\to\) `gate1.validity.Kbar_2`), `control_fail_missing_key` (\(\to\) `output.values_present`, `output.values_finite`). In all 15 probes the panel's independent gate replica matches the shared verifier's `passed`, numeric `failed_checks`, and echoed values.

### Window arithmetic

`example_C7_3p31` in `output.json`: with \(C_7=3.31\),
\[
 7/3.31=2.1148036253776437\le\phi(\overline{C_7})\le\phi(C_5)\le2.5,
\]
and if Vrana's maximum-point theorem is accepted, \(\phi(\overline{C_7})\le7/3=2.3333333333333335\). At the Lean lower edge \(C_7=3.258840066218353\), \(7/C_7=2.1480035404508175\). The window table in `output.json` lists both bounds for \(C_7\in\{3.258840066218353,3.25884,3.27,3.29,3.30,3.31,3.317\}\). Note the map's rounded `3.25884` is \(6.6\times10^{-8}\) below the exact Lean literal `3.258840066218353`; the panel treats the exact Lean value as the hard lower edge.

## Exact vs numerical vs quoted

- **Exact algebra / written derivation:** all tier classifications and relations; the diagonal independent-set argument for \(\phi(C_7\boxtimes\overline{C_7})\ge7\); the conditional equality \(\phi(C_5^{\boxtimes2})=5\) when \(\phi(C_5)=\sqrt5\); the logical tier distinctions. Witness tables use terminating decimals (exact rationals).
- **Computer-assisted (shared verifier, floating point):** `passed`/`failed_checks` on the 15 probes, obtained black-box via `subprocess` from `checks/verify_candidate.py`; the verifier's built-in tolerances are \(10^{-12}\) for most inequalities and \(10^{-9}\) for complement duality. Our independent replica uses the same tolerances and matches all 15 probes.
- **Quoted/conditional (needs Vrana validity audit):** the map §4 line 80/83 squeeze/ordering (`MAP_STATED`), and the Vrana maximum-point bound \(\phi(\overline{C_7})\le7/3\) and exact S1/S2 equalities (`VRANA_CONDITIONAL`). We do **not** claim to have re-proved exp90/Vrana; the prior audit `curvature-asymmetry/notes/theory_audit.md` is cited for the co-order direction and the maximum-spectral-point facts.
- **Heuristic only:** manifest keyword lint (full-definition example: 0 warnings; nine-numbers-only example: 6 warnings) and slack diagnostics. Never gate failures.
- **Not claimed:** no probe is a genuine functional or spectral point; no bound on \(\Theta(C_7)\) is moved. `axiom_panel` cannot certify a candidate from nine numbers — see `vrana_axiom_checklist.md`.

## What this kills / finds

- **Kills the belief that the automated Species-2 gate enforces Vrana consistency.** Explicit black-box-confirmed counterexamples pass `checks/verify_candidate.py` while violating map-stated ordering/squeeze (W1, W2), the Vrana max-point bound (W3), certified \(\Theta(C_7)\) / \(\alpha\) lower bounds (W4, W5, W7), and exact Vrana normalization/multiplicativity (W6).
- **Gate coverage gaps identified:** no lower bound on \(C_7\) beyond the upper gate `< vartheta`; no lower validity bounds on product entries; no ordering/monotonicity check; no \(C_5\le2.5\) or \(\overline{C_7}\le7/3\) check; no \(\overline{K_m}=m\) equality check; no \(n=2\) complement-duality entries; complement duality only at \(n=1\).
- **For sync:** use `axiom_panel.py` on every Species-2 candidate and require the five-axiom checklist evidence; a gate pass alone is `gate_pass_consistent_with_all_checked_relations` at best and never a spectral point.
- **Closed-bucket check:** this is a red-team audit, not a candidate proposal. Closest buckets [1, 3, 16] (nonnegative packing/complement duality, Hilbert/PSD/orthogonal-rep/theta, fractional Haemers) are only the context of the spectral-point axioms; no new mechanism is proposed and no closed engine is re-run.
