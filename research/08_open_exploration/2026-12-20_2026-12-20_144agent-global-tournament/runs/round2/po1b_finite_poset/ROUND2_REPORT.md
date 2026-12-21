# Round 2 — PO-1b report: global definition of `POD1C-FINITE-POSET-ANSATZ`

- **Workstream:** `po1b_finite_poset` (PO-1b), directory `runs/round2/po1b_finite_poset/`
- **Tree:** `c5f2cc0dd3e255de`; **task:** `task-14` (alias `r2-po1b`); **lead:** `pod1-opspace`
- **Assigned agents:** `pod1-opspace`, `p1c-w1`, `p1c-w3` (support `p2-w04`); `p1c-w2` was assigned to PO-2, not PO-1b
- **Status:** `blocked_open_no_witness` — **not refuted on the screened finite family, but not globalized**. No candidate admitted.

## Object

Round-1 candidate `POD1C-FINITE-POSET-ANSATZ` (`runs/round1/pod1_transplant/subteams/operator_spaces/agents/p1c-w3/candidates/finite_poset_ansatz/`):

`c = 0.30685`, `x = 1/c = 3.258921297050676`, `y = 7c = 2.14795`, `xy = 7`.

- `C(C7) = conv_down( TH(Cbar7) ∪ {c·1_7} )`
- `C(Cbar7) = TH(C7) ∩ {b ≥ 0 : Σ_v b_v ≤ 1/c}`
- `C(C5) = TH(Cbar5)`; `C(G) = TH(Gbar)` on the other minimal-poset graphs.
- Products in round 1: `C(C7²)=conv_down(TH(Cbar7²) ∪ C(C7)⊗C(C7))`, `C(C7×Cbar7)=conv_down(TH(Cbar7×C7) ∪ C(C7)⊗C(Cbar7))`, `C(C5²)=TH(Cbar5²)`.

The round-1 tuple has no definition of `C(G)` for all finite graphs and no proof of the Vrana body axioms / closure. Acceptance for PO-1b requires a global proof or an explicit product/co-homomorphism witness.

## Verdict

**No explicit product-validity or co-homomorphism/monotonicity violation was found in the screened family; and no global definition/proof was obtained.** The ansatz therefore remains a **gate-only finite-poset diagnostic**:

- it is **not** a Vrana spectral point and **not** an upper bound on `Θ(C7)`;
- it is **not** admitted to the survivor pool;
- Round-1 artifacts were frozen and not modified.

Per the lead's Round-2 time-box ("continue PO-1b only if you have a genuine global definition/refutation; if it is also blocked by a finite-poset monotonicity witness, report the precise kill"), PO-1b is reported as **blocked / open with no counterexample witness**. No finite-poset monotonicity kill was found.

## Gate v7 rerun of the Round-1 candidate

Fresh shared-verifier run on `runs/round1/pod1_transplant/subteams/operator_spaces/agents/p1c-w3/candidates/finite_poset_ansatz/manifest.json`:

- `gate_version = 2026-12-20-v7`, `passed = true`, `failed_checks = []`, **42/42 formal checks** (includes `Cbar7≤C5≤C7`, `P3/C4≤Kbar2`, `P6≤Kbar3`, `P6≤C7`).
- Evidence: `contrib/pod1-opspace/gate_result_v7_round1_candidate.json`.
- A formal numeric pass is necessary, never a proof; the round-1 gate_result was frozen and not overwritten.

## Evidence by contributor

### `pod1-opspace` (lead) — `contrib/pod1-opspace/`

Files: `submission.json`, `script.py` (exit 0, `-B -W error`, no warnings), `output.json`, `stderr.txt`, `README.md`, `gate_result_v7_round1_candidate.json`.

1. **Direct co-homomorphisms `Cbar7 → C7`.** Enumerated all homs `C7 → Cbar7` (equivalent to co-homs `Cbar7→C7`): **15806 maps**, **344 distinct multiplicity vectors**. For every multiplicity vector `m`, solved `max_{b∈TH(Cbar7)} m·b` (GLS SDP): maximum **3.0000000444** at `m=(1,1,0,2,0,1,2)`, well below the threshold `1/c = 3.2589212971`. Every `b∈C(C7)` pulls back into `C(Cbar7)` for these co-homs: **passes**.
2. **Product-validity alternating search** (`C(G)⊗C(H) ⊆ STAB(G⊠H)◦`): alternating MWIS (HiGHS MILP) / theta-support SDP on 10 base pairs (`C5|C5`, `C5|C7`, `C5|Cbar7`, `C7|C7`, `C7|Cbar7`, `C7|P6`, `C9|Cbar7`, `Cbar7|Cbar7`, `Cbar7|P6`, `Pet|Cbar7`). Maxima are all `1.0000000` within solver tolerance **≤2.8×10⁻⁸**; none above `1+1e-5`.
3. **Disjoint-union / monotonicity screening.** Enumerated all `G,H` that are disjoint unions of ≤4 base graphs from `{P3,C4,C5,P6,C7,Cbar7,C9,Pet,K1}` with `θ(G)≤θ(H)` and `φ(G)>φ(H)`: **22 candidate pairs**. All co-hom-infeasible:
   - 19 by the chromatic obstruction `χ(\bar G)>χ(\bar H)` (join chromatic numbers add; complement chromatic values: `Cbar7→C7:3`, `C5→Cbar5:3`, `C7→Cbar7:4`, `C9→Cbar9:5`, `Pet→JP:5`, `P6→3`, `P3/C4→2`, `K1→1`);
   - 3 equal-chromatic classes — `Cbar7⊔C9` against `{P3,C4}⊔C5⊔C5`, `C5⊔C7⊔K1`, `C5⊔C5⊔K1⊔K1` — exact binary MILP for `hom(\bar G→\bar H)` (HiGHS) is **infeasible**.
4. **Other necessary conditions** (from the joint screens): `c≤1/3`; apex² validity `c²·10=0.941569<1`; `C7×Cbar7` tight on the diagonal independent set (supremum 1, so any larger `c` fails); `C7^⊗n` apex records all `<1`.

### `p1c-w1` — `contrib/p1c-w1/`

Files: `submission.json`, `script.py` (7.5 s, exit 0), `output.json` = `output.txt`, `stderr.txt` (empty), `README.md`.

- Universe **258 graphs ≤49 vertices**: 19 base controls (`K_m`, `Kbar_m`, `C6`, `C8`, `Cbar5`, `Cbar9`, `Pbar6`, …), 161 strong products (all 2-factor products and `Kbar_m` products = repeated unions), 78 disjoint unions. Exact base co-hom table over 19 base graphs: **131 nontrivial ordered co-hom edges** in `output.json:base_cohom_table`.
- **Value screen:** 61 pairs with `φ(G)>φ(H)` passing the necessary `θ(G)≤θ(H)` and `α(G)≤α(H)` filters.
  - **34** certified non-co-hom by the fractional-chromatic obstruction `χ_f(\bar G) ≥ |V|/ω(G) > χ_f(\bar H)`;
  - **19** certified NO by exact bounded backtracking;
  - **8** hit node limits with NO map found (inconclusive, not certified);
  - **0 YES** (no monotonicity witness).
  - The 8 inconclusive pairs: `Kbar3⊠C9→Kbar4⊠C7 (=3C9→4C7)`, `C5⊔Cbar7→K4⊠C9`, `C5⊔C9→C4⊠C7`, `C5⊔C9→C7⊠Pbar6`, `P6⊔C9→C5⊠C7`, `P6⊔C9→C7⊠Cbar5`, `C9⊔Kbar3→C5⊠C7`, `C9⊔Kbar3→C7⊠Cbar5`.
- Body contravariance: defined bodies are valid subsets of `STAB◦`; independent sets map injectively under co-homs so `STAB◦` pullback is automatic; no new violation found. Control values: `φ(K_m)=1`, `φ(Kbar_m)=m`; no `H` with `θ(H)∈[θ(Cbar7), y)` admitted a co-hom from a raised graph.

### `p1c-w3` — `contrib/p1c-w3/`

Files: `submission.json`, `script.py` (14.4 s, exit 0), `output.json`, `output.txt`, `README.md`, `pair_search_lib.py`, `alpha_cbar7_cube.py/.json/.log`.

1. **Written proof — theta-body tensor lemma:** `TH(Gbar)⊗TH(Hbar) ⊆ TH(overline{G⊠H}) ⊆ STAB(G⊠H)◦` for all graphs `G,H` (orthonormal representations `u_i⊗v_j`, handle `c⊗d`). Since `C(Cbar7)⊆TH(C7)=TH(overline{Cbar7})`, `C(C5)=TH(Cbar5)`, and the unmodified corners are theta bodies, all products not involving the `C(C7)` apex are valid automatically. Apex²: `c²·α(C7²)=0.941569225<1`.
2. **Apex × C(H) screens** (`max m·b`, `c·max`): `C5 3.196557663→0.9808637188`; `Cbar7 3.258921297→1.0000000002` (exactly tight at the diagonal); `C7 3.083872385→0.9462862414`; `P6 3.000000044→0.9205500134`; `C9 3.046519689→0.9348245666`; `Pet 3.223716665→0.9891974586`. All ≤1.
3. **Product search:** all 11 base pairs with `|V(G⊠H)|≤49` — `P6×P6, P6×C5, P6×C7, P6×C̄7, C5×C5, C5×C7, C5×C̄7, C5×C9, C7×C7, C7×C̄7, C̄7×C̄7` — alternating MWIS/SDP best values all `1.0000000` within solver tolerance `≤5e-8`; no value above `1+1e-5`. (`C7×Pet` screened via apex×Pet: `0.9892<1`.)
4. **`C7^⊗n` uniform apex records** all `<1`: d1 `0.92055`, d2 `0.941569225`, d3 `0.9534377051`, d4 `0.9574768139`, d5 `367→0.9983819078` (tightest), d6 `0.9257384705`, d7 `3670→0.9400456792`, `3686→0.9441439710`; audited d=700 root `(c·3.2588407547)^700=0.9828484928`.
5. **`Cbar7^3`:** MILP on 343 vertices / 21266 edges gives `8≤α(Cbar7^3)≤9`; uniform tensor weight `≤9/(7c)^3=0.9081759702<1`.

### `p1c-w2` (PO-2, not PO-1b) — `runs/round2/po2_msquad/contrib/p1c-w2/`

Lead notified that **PO-2 is refuted** (`P2-W22-MS-QUAD-47` fails Gate v7 monotonicity `P6 ≤ Kbar3`). `p1c-w2` stopped immediately on lead order; only stop-note `README.md` and `submission.json` were written (no script/output/candidate; no surviving candidate claimed). Its round-1 artifacts were not modified.

## Residual open items

- **No global definition** of `C(G)` for all finite graphs; **no proof** of Kronecker closure `C(G)⊗C(H)⊆C(G⊠H)` for all `G,H`; **no proof** of contravariance for all co-homomorphisms.
- 8 node-limit co-hom tests in `p1c-w1`'s 61 dangerous pairs are inconclusive (NO map found, not certified non-co-hom).
- No proof of apex×theta(`C7^{n-1}`) pinches for `n≥3` beyond tested records; no nonuniform product-validity theorem for products with a `C7` apex factor.
- Only finite screens were performed; no violation witness and no survivor.

## Artifact paths

- `runs/round2/po1b_finite_poset/ROUND2_REPORT.json`, `ROUND2_REPORT.md` (this report)
- `runs/round2/po1b_finite_poset/contrib/pod1-opspace/`
- `runs/round2/po1b_finite_poset/contrib/p1c-w1/`
- `runs/round2/po1b_finite_poset/contrib/p1c-w3/`
- `runs/round2/po2_msquad/contrib/p1c-w2/` (PO-2 stop note)
- Round-1 candidate: `runs/round1/pod1_transplant/subteams/operator_spaces/agents/p1c-w3/candidates/finite_poset_ansatz/`
- SHA-256 of the three PO-1b submission.json and script.py files: recorded in `ROUND2_REPORT.json:artifacts`.
