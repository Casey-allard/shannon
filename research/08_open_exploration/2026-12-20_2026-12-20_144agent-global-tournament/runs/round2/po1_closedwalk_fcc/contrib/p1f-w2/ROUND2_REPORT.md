# ROUND2_REPORT — p1f-w2 / PO-1 (`P2-W04-CLOSEDWALK-FCC` refutation)

**Verdict:** REFUTED (exact). `C(G)=D_w QSTAB(G)° ∩ STAB(G)°`,
`w_v=c4^3 c5^(-2.23)`, `φ=1/max_{b∈C(G)} min_v b_v` is not a spectral point.
Round-1 gate pass is mirage: it violates Vrana (S3)/(C4) co-homomorphism
monotonicity on the gate graphs and Vrana (C2) tensor closure on `C9 ⊠ C9`.

## 1. Co-homomorphism refutation (exact homomorphisms, `G≤H ⟺ hom(Ḡ→H̄)`)

| relation | hom | map |
|---|---|---|
| `C4 ≤ Kbar_2` | `C4̄ → K2` | `[0,0,1,1]` |
| `Kbar_2 ≤ C4` | `K2 → C4̄` | `[0,2]` |
| `P3 ≤ Kbar_2` | `P3̄ → K2` | `[0,0,1]` |
| `Kbar_2 ≤ P3` | `K2 → P3̄` | `[0,2]` |
| `P6 ≤ Kbar_3` | `P6̄ → K3` | `[0,0,2,2,1,1]` |
| `Kbar_3 ≤ P6` | `K3 → P6̄` | `[0,2,4]` |
| `P6 ≤ C7` | `P6̄ → C7̄` | `[0,0,4,4,2,2]` |

Forced values for any spectral point: `φ(P3)=φ(C4)=φ(Kbar_2)=2`, `φ(P6)=φ(Kbar_3)=3`,
and `φ(P6)≤φ(C7)`. Candidate: `P3=2.4369773604518072` (+0.436977),
`C4=2.068510089292281` (+0.068510), `P6=3.373720863910995` (+0.373721),
`C7=3.278602262107158` (so `φ(P6)−φ(C7)=+0.095119`).
Independent recomputation of all 14 gate values matches frozen `output.json` to `≤1.8e-15`.

## 2. Exact-arithmetic certificate (C4)

`C4`: `c4=21`, `c5=61`, `χ̄_f(C4)=2`, so
`φ_cand(C4)=2·61^(223/100)/21^3 = 2·61^(223/100)/9261`.
- Integer certificate: `61^223 > 9261^100` (TRUE; bits 1323 vs 1318; `log10` ratio 1.4627647872).
- Certified rational bracket (`q=10^12`): `61^(223/100) ∈ [9578.235968467907, 9578.235968467908]`
  verified exactly (`L^100 < 61^223 < U^100`).
- Hence `φ_cand(C4) ∈ [2.068510089292280963..., 2.068510089292281179...]`, entirely `>2`,
  violating `φ(C4) ≤ φ(Kbar_2)=2`.

## 3. Independent tensor-closure (C2) counterexample on `C9 ⊠ C9`

`C9`: `c4=19`, `c5=51`, `w0=6859/51^(223/100)=1.06752808672514894...`.
Take `b=(2w0/9)·1_9 = 0.23722846371669976...·1_9`.
- `b/w0=(2/9)1_9=(1/9)Σ_{i=0}^{8}1_{edge(i,i+1)} ∈ QSTAB(C9)°`, so `b∈D_w QSTAB(C9)°`.
- `α(C9)=4` (exhaustive over 512 subsets), `w0<9/8` (exact: `8^100·6859^100 < 9^100·51^223`),
  so `b(I)≤4·(2w0/9)=8w0/9<1` for all independent I; `b∈STAB(C9)°`. Thus `b∈C(C9)`.
- Explicit independent set `J` of size 18 in `C9⊠C9` (pairwise non-adjacency verified):
  `[(0,0),(0,4),(1,2),(1,6),(2,4),(2,8),(3,1),(3,6),(4,3),(4,8),(5,1),(5,5),(6,3),(6,7),(7,0),(7,5),(8,2),(8,7)]`.
- `Σ_J (b⊗b) = 18·(2w0/9)^2 = (8/9)w0^2 = 1.012992191952939659... > 1`
  (exact: `8^50·6859^100 > 9^50·51^223`, `log10` margin 0.2803048936; rational lower bound
  `1.012992191952939379... > 1`).
- So `b⊗b ∉ STAB(C9⊠C9)° ⊇ C(C9⊠C9)`: `C(C9)⊗C(C9) ⊄ C(C9⊠C9)`. Tensor closure fails.

## 4. Artifacts & hashes (sha256)

- `script.py` — self-contained, exit 0, `-W error`, `run.log` empty (~2 s).
- `output.json` — full machine-readable evidence.
- `README.md`, `submission.json`, `ROUND2_REPORT.json`.
- Frozen inputs not modified; hashes recorded in `output.json` or computed alongside.

## 5. Status table

| Claim | Status |
|---|---|
| Homomorphisms (7 maps) | proved/procedurally exact (backtracking, edge-checked) |
| `φ_cand(C4)>2` | computer-assisted (exact arithmetic) |
| `C(C9)⊗C(C9)⊄C(C9⊠C9)` | computer-assisted (exact arithmetic), explicit b, J |
| Candidate `P2-W04-CLOSEDWALK-FCC` | **killed / refuted** |
