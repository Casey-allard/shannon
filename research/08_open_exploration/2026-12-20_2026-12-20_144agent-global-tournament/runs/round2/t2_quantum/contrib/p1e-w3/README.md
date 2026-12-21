# p1e-w3 — Round-2 T-2: graph-homomorphism correlation-polytope hierarchy

**Agent:** `p1e-w3` · **Workstream:** T-2 (`t2_quantum`, owner `pod1-qinfo`) · **Pod:** `pod1_transplant` · **Subteam:** `quantum_information`
**Status:** `killed` / `proved (written proof)` no-go + exact-arithmetic certificates. `is_candidate=false`, `gate_passed=false`. Zero candidates pass gate v7.

## Named closed assumption attempted

This round does **not** reuse the Round-1 non-signaling collapse to fractional packing as a new point and does **not** use flat/Hilbert PSD bounds. The fresh route is the **graph homomorphism game over correlation polytopes**:

- **A1 (almost-quantum / quantum-commuting vs quantum/θ):** the almost-quantum set strictly enlarges the quantum set, \(Q\subseteq \tilde Q\subseteq Q_c\). Could the enlarged nonlocal-game threshold yield a new multiplicative upper bound outside \(\vartheta,\vartheta',\vartheta^+\), i.e. outside Buckets 2/3/10?
- **A2 (Bell-local polytope vs quantum):** the local (Bell-local) polytope is strictly smaller than the quantum set. Could a local-polytope game threshold be a submultiplicative bound below \(\vartheta(C_7)\) while exceeding \(\vartheta(\overline{C_7})\)?

Both fail; the exact obstruction is below.

## Definitions

For a graph \(H\) and a class \(\mathcal C\in\{\mathrm{loc},q,\mathrm{aq},qc,\mathrm{ns}\}\) of two-player correlations, let \(\chi_{\mathcal C}(H)\) be the least integer \(q\) such that the homomorphism game \(H\to K_q\) has a perfect \(\mathcal C\)-strategy. Equivalently, the correlation-polytope threshold of the colouring game. Put
\[
\phi_{\mathcal C}(G):=\chi_{\mathcal C}(\overline G).
\]
The two extreme classes are classical graph invariants:
- Bell-local (deterministic) \(=\chi(\overline G)=\bar\chi(G)\), the **integer clique-cover number** of \(G\);
- non-signaling \(=\chi_f(\overline G)=\bar\chi_f(G)\), the **fractional clique-cover number** of \(G\).

## Theorem T2-A (correlation-hierarchy sandwich / integrality squeeze)

For every finite graph \(G\), since \(\mathrm{NS}\supseteq Q_c\supseteq\tilde Q\supseteq Q\supseteq\mathrm{loc}\),
\[
\bar\chi_f(G)=\chi_f(\overline G)\le \chi_{qc}(\overline G)\le
\chi_{\mathrm{aq}}(\overline G)\le \chi_q(\overline G)\le \chi(\overline G)=\bar\chi(G).
\]
Every intermediate quantity is an **integer** (a chromatic threshold). On the gate graphs:

| graph | \(\chi_f(\bar G)=\bar\chi_f(G)\) exact | intermediate integer interval | \(\chi(\bar G)=\bar\chi(G)\) |
|---|---:|---:|---:|
| \(\overline{K_2},\overline{K_3},\overline{K_4}\) | 2, 3, 4 | [2,2], [3,3], [4,4] | 2, 3, 4 |
| \(P_3\) | 2 | [2,2] | 2 |
| \(C_4\) | 2 | [2,2] | 2 |
| \(P_6\) | 3 | [3,3] | 3 |
| \(C_9\) | \(9/2=4.5\) | [5,5] | 5 |
| Petersen | 5 | [5,5] | 5 |
| \(C_5\) | \(5/2=2.5\) | **[3,3]** | 3 |
| \(C_7\) | \(7/2=3.5\) | **[4,4]** | 4 |
| \(\overline{C_7}\) | \(7/3=2.333\ldots\) | **[3,3]** | 3 |
| \(C_5^{\boxtimes2}\) | \(25/4=6.25\) | [7,8] | 8 |
| \(C_7^{\boxtimes2}\) | \(49/4=12.25\) | [13,14] | 14 |
| \(C_7\boxtimes\overline{C_7}\) | \(49/6=8.166\ldots\) | [9,11] | 11 |

**Exact consequence at \(C_7\):**
\[
\frac72\le \chi_q(\overline{C_7})\le\chi(\overline{C_7})=4
\quad\Longrightarrow\quad
\chi_{\mathrm{aq}}(\overline{C_7})=\chi_q(\overline{C_7})=\chi_{qc}(\overline{C_7})=4
\]
(and likewise on \(C_5\) and \(\overline{C_7}\) all intermediate values are pinned to 3). Hence **every** homomorphism-game threshold functional from any of these correlation polytopes takes the value \(4>\vartheta(C_7)=3.317667207\ldots\) on \(C_7\) and fails Species-2 Gate 3. The squeezed interval for \(C_7\) contains only the single integer \(4\).

## Theorem T2-B (complement-dual ceiling for assisted lower bounds)

If \(\psi\) is any valid lower bound on the Shannon capacity, e.g. a one-shot or Fekete quantum/NS/almost-quantum assisted independence parameter, then \(\psi(\overline{C_7})\le\Theta(\overline{C_7})\le\vartheta(\overline{C_7})=2.109916264\ldots\). Therefore the natural complement-dual upper bound obeys
\[
\phi(C_7)=\frac{7}{\psi(\overline{C_7})}\ge \frac{7}{\vartheta(\overline{C_7})}=\vartheta(C_7),
\]
so it cannot satisfy Gate 3 (`C7 < vartheta(C7)`); the required strict margin is impossible. This blocks turning any correlation-game lower bound into the asymmetric upper point by complement duality.

## Theorem T2-C (independence-game / assisted-independence collapse fails Gate 0)

Any one-shot correlation parameter that is normalized as an assisted independence number and bounded by \(\alpha^*(G)\le\lfloor\vartheta(G)\rfloor\) is at most 3 on \(C_7\):
\[
\alpha(C_7)=\alpha^*(C_7)=\lfloor\vartheta(C_7)\rfloor=3
\]
(explicit independent set \(\{0,2,4\}\); exact \(\mathbb{Z}[\rho]\) interval gives \(\lfloor\vartheta(C_7)\rfloor=3\)). This is strictly below the v7 gate0 certified lower bound \(3.258840066218353\), so such parameters fail `gate0.known_lower_bound.C7`. The same happens to local/quantum/almost-quantum/tracial independence numbers on \(C_7\).

## Theorem T2-D (monotone game-value sandwich)

If a functional is defined as a normalized optimal value of a single nonlocal game whose quantum optimum equals an upper bound \(u(G)\le\vartheta(G)\) (e.g. the Lovász-theta game), then every larger correlation class \(\mathcal C\supseteq Q\) gives value \(\ge u\), and every smaller class \(\mathcal C\subseteq Q\) gives value \(\le u\), pointwise for every graph. Choosing \(u=\vartheta\): the former fails Gate 3 on \(C_7\) unless it drops below \(\vartheta(C_7)\), the latter fails Gate 3 on \(\overline{C_7}\). An asymmetric point requires a construction that is **not** a monotone relaxation of one quantum-optimal game. This is the same wall as the standard theta/Schrijver/Szegedy collapse and is a structural no-go for the whole "replace Q by a nested correlation polytope" route.

## Exact certificates (script.py, output.json)

- \(\rho=2\cos(\pi/7)\), \(\rho^3=\rho^2+2\rho-1\); rational isolating interval with 80 digits; exact rational interval arithmetic.
- \(\vartheta(C_7)=-1+6\rho-2\rho^2=3.31766720739409539\ldots\), \(\vartheta(\overline{C_7})=5+2\rho-2\rho^2=2.10991626417474238\ldots\); exact rational intervals prove \(3<\vartheta(C_7)<7/2<4\), \(2<\vartheta(\overline{C_7})<7/3<3\). All gate inequalities are decided exactly/rational, not by floating point.
- Maximal cliques enumerated by Bron–Kerbosch for all 14 gate graphs; exact fractional primal/dual certificates give \(\bar\chi_f\): uniform \(x_v=1/\omega\) and maximal-clique cover weights \(1/r\) on the regular graphs; explicit non-uniform exact witnesses for \(P_3,P_6\). Residual 0.
- Integer clique-cover numbers \(\bar\chi(G)\) solved by a HiGHS MILP (via `scipy.optimize.milp`) over all maximal cliques; explicit covers and MILP dual bounds recorded. Values: `2,3,4,2,2,3,5,5,3,4,3,8,14,11` for `Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`.

## Gate v7 verdicts (CANDIDATE KILLS)

The shared verifier v7 (`checks/verify_candidate.py`, 14-key Species 2) was run on both concrete functionals. Each passes **every** check except `gate3.C7_below_vartheta`:

- **`candidate/` — `POD1E-W32-HOM-LOCAL-CLIQUECOVER`** (Bell-local homomorphism threshold \(\phi_{\mathrm{loc}}=\bar\chi(G)\), fresh correlation-polytope functional). Gate exit 2; `passed:false`; only failed check `gate3.C7_below_vartheta` (value 4 vs \(\vartheta(C_7)=3.317667\)). It passes Gate 0 (all 14 known lower bounds and monotonicity), Gate 1 validity/submultiplicativity (exact equalities: \(C_5^2=9\), \(C_7^2=16\), \(C_7\boxtimes\overline{C_7}=12\)), Gate 2 (\(3\ge\sqrt5\)), Gate 3 on \(\overline{C_7}\) (\(3>2.109916\)), and complement duality (\(12\ge7\)). Retained kill.
- **`candidate_ns/` — `POD1E-W32-HOM-NS-FRAC`** (non-signaling homomorphism threshold \(\phi_{\mathrm{ns}}=\bar\chi_f(G)\), the NS limit of the same hierarchy and the Round-1 fractional-clique-cover collapse). Gate exit 2; `passed:false`; only failed check `gate3.C7_below_vartheta` (value \(7/2=3.5\)). Retained kill.

The intermediate almost-quantum/quantum/quantum-commuting thresholds are squeezed to integer values in the table above; on \(C_7\) all equal 4, so they fail Gate 3 exactly like the local endpoint. No candidate passes.

## What is proved vs exact vs numerical

- **Proved (written proof):** T2-A sandwich/integrality squeeze; T2-B complement-dual ceiling; T2-C independence collapse; T2-D monotone game-value sandwich; multiplicativity of the clique-cover and fractional clique-cover bounds under strong product (clique covers of \(G\boxtimes H\) use all products of covering cliques).
- **Exact arithmetic / MILP certificates:** all fractional certificate values, all integer clique-cover optima (HiGHS with explicit covers), all \(\mathbb{Z}[\rho]\) bounds.
- **Numerical/display only:** decimal renderings of fractions and of \(\vartheta\); the gate threshold comparisons replicate current gate float semantics but margins are \(\ge0.18\) or \(\ge0.22\), vastly above float error.

## Closed-bucket audit

- **Bucket 1** (fractional clique cover / nonnegative packing) is the NS endpoint \(\bar\chi_f(C_7)=7/2\) (Round-1 kill; reused only as the NS limit/control, not claimed as a new point).
- **Buckets 2/3/10** (Lovász/Schrijver/Szegedy \(\vartheta\), EA \(O_p\), non-self-dual cones): the quantum endpoint is \(\chi_q(\overline{C_7})\), pinned to the classical value 4 here; no \(\vartheta\)-improvement arises. The functional is not a flat/Hilbert PSD norm; it is an integer homomorphism-game threshold.
- **Bucket 7/entropic:** not used.
- **Theorem T2-D** recalls the standard \(\vartheta/\vartheta'\) ceiling (already closed) as the qualitative reason monotone game relaxations cannot be asymmetric; no new closed assumption is claimed broken.
- **Novelty:** the Bell-local and almost-quantum homomorphism thresholds on the 14-key v7 gate are fresh computations relative to Round 1, but they collapse to classical integer clique-cover numbers at \(C_7\) and fail Gate 3; the almost-quantum/quantum intermediate classes are proved to be pinned to 4 on \(C_7\) by the integrality squeeze. No asymmetric spectral point survives.

## Files

- `script.py` — full exact audit; writes `output.json`, prints deterministic summary.
- `output.json` — captured exact output (graph certificates, intervals, gate previews).
- `script_stdout.txt`, `script_stderr.txt` — captured logs (stderr empty).
- `submission.json` — Round-2 submission.
- `candidate/{manifest.json,evaluate.py,output.json,gate_result.json}` — local clique-cover kill.
- `candidate_ns/{manifest.json,evaluate.py,output.json,gate_result.json}` — NS fractional clique-cover kill/control.

## Reproduction

```bash
cd runs/round2/t2_quantum/contrib/p1e-w3
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
# from campaign root:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py --manifest runs/round2/t2_quantum/contrib/p1e-w3/candidate/manifest.json \
  --json-out runs/round2/t2_quantum/contrib/p1e-w3/candidate/gate_result.json
```

Expected: `script.py` exit 0; verifier exit 2 with `passed:false`, failed `gate3.C7_below_vartheta`.

## Falsifiers

- T2-A: a graph with \(\chi_f(\overline G)>\chi(\overline G)\) or a non-integer \(\chi_{\mathcal C}\); on \(C_7\) an explicit quantum/almost-quantum strategy for \(\overline{C_7}\to K_3\) (which would violate \(\chi_f=7/2\) and the recorded fractional chromatic bound).
- T2-B: a valid lower bound \(\psi(\overline{C_7})>\vartheta(\overline{C_7})\), impossible since \(\Theta(\overline{C_7})\le\vartheta(\overline{C_7})\).
- T2-C: an assisted independence parameter on \(C_7\) exceeding \(\lfloor\vartheta(C_7)\rfloor=3\), contradicting Beigi/Cubitt–Mančinska–Roberson–Severini–Stahlke–Winter; or a v7 pass with value \(<3.258840066218353\) ruled out by Gate 0.
- T2-D: a monotone correlation-set game whose threshold is not pointwise ordered relative to its quantum value (would break the definition of nested strategy sets).


---

**Final shared-gate rerun note (lead):** after the Round-2 gate update to `GATE_VERSION=2026-12-20-v7`, all three worker candidate/kill records in this directory were re-run through `checks/verify_candidate.py`; the `gate_result.json` files now carry gate version `2026-12-20-v7`. The failure lists are unchanged from v6 (the added v7 co-homomorphism inequalities P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7 are all satisfied by these vectors). Text above that says 'v6' records the schema under which the analysis was performed.
