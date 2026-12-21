# Pod S / W3 Phase 14 — structural constructions in Q_H² (G = Q_H(1,1,2,3))

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-113, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase14/pod_s_spectral/w3_structural_codes/` only |
| status | phase-14 complete; **baseline code size 225 only; no construction >225 found** in the structural work; θ² upper299.548; targets226/248 not reached |

## 0. Setup and answer

\(G=Q_H=C_7^{\boxtimes4}/H\), \(H=\langle(1,1,2,3)\rangle\): 343 vertices, degree80, \(\alpha(G)=15\) exact (accepted from lead/w2), \(\vartheta(G)=17.307456172184565\). \(G^2=G\boxtimes G\) has \(343^2=117649\) vertices, \(\Theta\)-bound \(\alpha(G^2)\le\vartheta(G)^2=299.548039152\), floor299. Lift: a code of size m in \(G^2\) lifts to an \(H^2\)-invariant code of size \(49m\) in \(C_7^8\).

**Results:**
1. **Baseline product:** any max independent set \(A\subset V(G)\), \(|A|=15\), gives \(A\times A\subset G^2\) independent of size \(15^2=225\); it lifts to the 105×105=**11025-word** \(H^2\)-invariant code in \(C_7^8\) (105=|H|·15). No size226/248 construction obtained.
2. **Row-fibre structure:** write \(Y_x=\{y:(x,y)\in I\}\). Conditions: each \(Y_x\) independent in G; for every edge \(x\sim x'\), \(Y_x\cup Y_{x'}\) is independent and disjoint (same column conflict). A row of size15 is a maximum independent set, hence dominating; every adjacent row must be empty. Thus 15 full rows from a max independent set A use all possible mass: baseline is maximal in that pattern.
3. **Max-independent-set sampling and private-neighbor reduction:** ILS from the saved size15 witness produced **46 distinct max independent sets** of G. For each, private rows relative to A are vertices outside A with exactly one neighbor in A; for a fixed a∈A these private rows form a clique (otherwise replacing a would give an independent set of size16). Across all 46 max sets, the maximum independent subset inside the private rows has size **≤1**. Single-row reduction attempt: reduce row a by s columns to open columns for private rows; removing s columns can be recovered by at most s columns from the (clique) private rows, so **gain ≤0**; no >225 from this move. (46 max sets sampled, not exhaustive.)
4. **Upper bounds:** \(\alpha(G^2)\le\lfloor\vartheta(G)^2\rfloor=299\) (θ²=299.548039152); no sharper upper (e.g. row-fibre LP/clique cover) computed. Baseline225 leaves gap74; targets226/248 open.
5. **Known-code lift / larger codes:** product of max \(H\)-invariant code in C7^4 (105 words) with itself gives11025; no H²-invariant >11025 construction found. No use of non-H-invariant C7^8 codes because projection does not preserve independence without invariant union. w2 runs a broader Q² ILS code search separately (no result incorporated here; none observed at wrap).

## 1. Files

* `scripts/01_maxset_private.py` → `outputs/01_structural_analysis.json`, `outputs/maxsets_sample.npy` — samples 46 max independent sets, private-neighbor analysis, baseline/θ²/targets.
* `README.md`, `submission.md`.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 2. Verdict / gaps

**Certified:** product code size225 in G², lift11025 in C7^8; row full15 forces adjacent rows empty; 46 max sets have private-row independent size≤1; single-row reduction gain≤0; θ² upper299. **Open:** any construction of size226–299 in G²; row-fibre LP/clique-cover upper below299; exact α(G²); use of larger C7^8 codes with H²-invariance. **No >225 construction found; no finite-only Θ claim.** Corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
