# p2-w09 — `coboundary_twist`: asymmetric skew-splitting / coboundary perturbations of F_θ on Vrana P1–P4

**Agent:** `p2-w09` · **Pod:** `pod2_vrana` · **Subteam:** `coboundary_twist`  
**Files:** [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json), candidate dirs under [`candidates/`](candidates/).  
**Gate version checked:** `2026-12-20-v5` (14 Species-2 keys, `STRICT_MARGIN=1e-9`).

Everything below is self-contained in `script.py` (runtime ≈ 10 s, deterministic, `python3 -B -W error`, no `__pycache__`).
The candidate evaluators are independent and self-contained; their exact captured outputs and gate results are in the candidate directories.

---

## 0. Bottom line

Starting from the Lovász point `F_θ(G,P)=H_{TH(Ḡ)}(P)` (Marton splitting `F_θ(G,P)+F_θ(Ḡ,P)=H(P)`), I tested the natural coboundary/skew-splitting deformation families:

| Family | Example | P1 | P2 | P3 | P4 | Norm. | Gate v5 | Verdict |
|---|---|---:|---:|---:|---:|---:|---|---|
| graph-only coboundary `F_θ+t·c(G)` | `c=log2(ω/α)·1_{θ>α}` | ✓ | ✗ (C7²) | ✗ (C7⊔K1) | ✗ (C5≤C7) | ✓ | **PASS** (`passed=true`) | **scalar mirage**, killed as spectral point |
| complement reflection `F_t` (prior) | `(1−t)F_θ(G)+tF_θ(Ḡ)` | ✓ | passes tested | ✗ (`\bar K_2`) | not reached | ✗ | **FAIL** (6 checks) | **duplicate** of prior killed `F_t` |
| complement-Lovász `h1=F_θ(Ḡ)` | `F_θ+tF_θ(Ḡ)` | ✓ | — | ✓ homogeneous | ✗ (`\bar C_7≤C_5`) | ✗ (`K_2,P_6`) | — | killed |
| affine-in-P vertex potential `⟨P,a_G⟩` | `a_G(v)=log2(deg+1)` | ✓ | ✓ exact | ✓ exact | ✗ (`\bar C_7≤C_5`) | ✗ (`K_2`) | **FAIL** (Gate 3 C7 only) | killed; full affine class proved window-impossible |
| entropy/graph-invariant mixtures | `c·H(P)`, `c(G)(H−F_θ)` | — | — | ✗ | — | — | — | killed by P3 |

**Proved statements (written proofs, checked symbolically/numerically in `script.py`):**

1. **P3 kills every graph-only coboundary.** If `h(G,P)=c(G)` is independent of `P`, `F=F_θ+t·h` satisfies P3 and `F(K₁,δ)=0`, then `c≡0`. P3 on `G⊔K₁` with mixture `p` gives `t·c(G⊔K₁)=t·p·c(G)` for all `p∈[0,1]`, hence `c(G)=0` (normalisation is not even needed).
2. **P3 fixes the complement-reflection span at the Lovász point.** For perturbations in `span{H(P), F_θ(G,P), F_θ(Ḡ,P)}`, P3's entropy coefficient is `1+t(c_H+c_G)`, so P3 forces `c_H+c_G=0` and leaves only the 1-dimensional direction `h1=F_θ(Ḡ,P)`. The prior `F_t` direction `s=F_θ(Ḡ)−F_θ(G)=2F_θ(Ḡ)−H` is **not** P3-compatible. `h1` is then killed by normalisation on `K₂` (`F(K₂,u₂)=t`) and by P4 at `\bar C_7≤C_5` with uniform measure (margin `t(log₂ϑ(C7)−log₂√5)=0.569205·t`).
3. **Affine-in-P (multiplicative log-coboundary) characterisation.** For `h(G,P)=Σ_v P_v a_G(v)`: P1 is automatic; P3 holds iff `a_{G⊔H}=a_G⊕a_H`; for `t>0` P2 is equivalent to pointwise strong-product additivity `a_{G⊠H}(x,y)=a_G(x)+a_H(y)`; P4 is equivalent to co-homomorphism monotonicity `a_H(w)≤a_G(φ(w))` for all `φ:\bar H→\bar G`; normalisation forces `a_G=0` on all perfect graphs; `a_G≥0` follows from `K₁≤G`.
4. **No affine-in-P perturbation can lower C7 below ϑ(C7) while keeping Gate 2.** In co-order `\bar C_7≤C_5≤C_7`, with `a_{C5},a_{C7}` constant on these vertex-transitive graphs, monotonicity gives `a_{\bar C7}≤a_{C5}≤a_{C7}` and nonnegativity. Gate 2 needs `√5·2^{t a_{C5}}≥√5`, i.e. `a_{C5}≥0`, hence `a_{C7}≥0` and `f(C7)=ϑ(C7)·2^{t a_{C7}}≥ϑ(C7)`.
5. **Finite zero certificate on the minimal poset.** Using verified co-homomorphisms `C5≤P6`, `\bar C7≤P6`, `C7≤C5²`, `C9≤C5²`, `Pet≤C5²` (explicit maps in `output.json → cohom_maps_verified`, all `is_homomorphism=true`), any admissible affine potential vanishes at `C5,\bar C7,C7,C9,Pet`; additivity then kills it on `C5²,C7²,C7×\bar C7`, and perfection kills `K₂,Kbar_m,P3,C4,P6`. So the affine class contributes exactly zero on all 14 gate graphs and on the minimal poset.

**Killed / not admitted:** no non-duplicate perturbation is a Vrana spectral point; the only gate-v5 passer is an explicitly killed graph-only mirage.

---

## 1. Gate-v5-passing scalar mirage (retained provisionally, killed as spectral point)

Candidate `P2-W09-GATE-MIRAGE-ALPHAOMEGA`:
```
F(G,P) = F_θ(G,P) + 0.02 · log₂(ω(G)/α(G)) · 1_{ϑ(G)>α(G)}
```
The indicator vanishes on all perfect graphs (there `ϑ=α`) and also on `Pet`, `C5²`, `C7×\bar C7` where `ϑ=α`. Hence `c` is nonzero only at `C7` (`log₂(2/3)`), `\bar C7` (`log₂(3/2)`), `C7²` (`log₂(2/5)`), `C9` (`−1`).

**Gate v5 result:** `passed=true`, exit 0, runtime ≈ 1.4 s, all 14 keys emitted. Values:
```
Kbar_2=2, Kbar_3=3, Kbar_4=4, P3=2, C4=2, P6=3, C9=4.3000629397, Pet=4,
C5=2.2360679775, C7=3.2908720335, Cbar7=2.1270957755,
C5_sq=5, C7_sq=10.8070420199, C7_x_Cbar7=7
```
Strict margins: `ϑ(C7)−C7 = 0.026795174` (`>1e-9`), `Cbar7−ϑ(\bar C7)=0.017179511` (`>1e-9`); `C7·Cbar7=7`.

**Exact Vrana violations (t=0.02):**
- **P2** (second inequality, `G=H=C7`, product distribution `u7⊗u7`, `I=0`):
  `F(C7)+F(C7)−F(C7²,P) = t·(2c(C7)−c(C7²)) = +0.0030400619` bits (`2c=-1.169925`, `c(C7²)=-1.321928`).
- **P3** (`G=C7,H=K1,p=1/2`): signed residual
  `F(C7⊔K1,½u7⊕½δ)−[½F(C7,u7)+½F(K1,δ)+h(1/2)] = t·(c(C7⊔K1)−½c(C7)) = −0.0141503750` bits
  (`α=4, ω=2, ϑ=ϑ7+1>4 ⇒ c=−1`).
- **P4** (`C5≤C7`, point mass): `F(C5,δ)−F(C7,φ_*δ) = t·(c(C5)−c(C7)) = +0.0116992500` bits.
- P1 and normalisation on perfect graphs hold (h is constant in P; c=0 on perfect graphs).

This shows the scalar 60-second gate is blind to P2/P3/P4 even in v5 (with the known-lower-bound and strict-margin additions).

---

## 2. Prior killed complement-reflection mixture `F_t` — duplicate

`P2-W09-FT-REFLECTION-DUPLICATE`: `F_t=(1−t)F_θ(G)+tF_θ(Ḡ)` at `t=0.01`, exactly the killed `F_t` of `research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/README.md` §3.4 item 6.

- It is **not** my perturbation: my graph-only mirage has `P`-independent shift and no `F_θ(Ḡ)` term; `F_t` is a complement-reflection (Marton-symmetrised) convex mixture preserving `δ=0`.
- Gate v5 **FAILS** 6 checks: `gate0.P3` (`1.98618499<2`), `gate0.P6` (`2.98786067<3`), `gate0.Pet` (`3.98124397<4`), and `gate1.validity.Kbar_2/3/4` (`2^{1−t},3^{1−t},4^{1−t}<2,3,4`).
- Passes scalar window: `C5=√5`, `C7=3.3026849250<ϑ7`, `Cbar7=2.1194876771>ϑ(\bar C7)`, product `=7`; `C9=4.3276081412`, `C4=2`.
- P3 witness on `\bar K_2=K_1⊔K_1`, `p=1/2`: `F_t(\bar K2,u2)=1−t=0.99` vs P3-required `1` (residual `−0.01` bits). Normalisation: `f_t(K2)=2^t=1.006956`, `f_t(\bar K2)=2^{1−t}=1.986185`. P6 anchor residual `−t·log₂(3/2)=−0.0058498` bits.
- Scalar prior-window upper bound from `f_t(C7)≥3.258840066`: `t≤0.0395267644`.

---

## 3. Affine-in-P vertex potentials (killed; exact certificate)

Candidate `P2-W09-DEGREE-POTENTIAL`: `a_G(v)=log₂(deg_G(v)+1)`, `F=F_θ+t⟨P,a_G⟩`, `t=0.01`.
Because `deg_{G⊠H}+1=(deg_G+1)(deg_H+1)`, this satisfies P1, **P2 exactly**, P3 exactly. It passes all gate0 known lower bounds and product inequalities, and fails gate v5 **only** at `gate3.C7_below_vartheta`: `C7=3.3543164550>ϑ(C7)=3.3176672074` (increasing `t` flips the failure to `Cbar7`/Gate 2; no sign of `t` works). It fails P4 at `\bar C7≤C5` (`log₂5−log₂3=0.736966`) and normalisation at `K₂` (`F(K₂,u₂)=t=0.01`).

Full affine class: see bottom-line items 3–5. Explicit co-homomorphisms used in the zero certificate (verified edge-preserving maps from `\bar H` to `\bar G`):
```
C5<=P6    : [2,5,5,0,0]
Cbar7<=P6 : [4,2,0,5,0,5,1]
C7<=C5sq  : [17,14,15,20,0,6,3]
C9<=C5sq  : [10,10,18,17,21,0,4,3,7]
Pet<=C5sq : [20,0,11,11,19,2,9,22,8,18]
C5<=C7    : [2,5,5,0,0]
Cbar7<=C5 : [4,1,4,2,0,3,1]
```

---

## 4. Skew-splitting defect `δ(G,P)`

For `F=F_θ+t·h`: `F(G,P)+F(Ḡ,P)−H(P)=t·(h(G,P)+h(Ḡ,P))`.
- `F_t`: `δ≡0` (Marton splitting preserved) yet P3/normalisation fail on `\bar K_2` — splitting preservation does not imply P3.
- `h1=F_θ(Ḡ,P)`: `δ=t·H(P)`, depends on `P` (not a graph invariant).
- graph-only `c`: `δ(G)=t(c(G)+c(Ḡ))` is a graph invariant, but P3 still kills `h`.
- affine potential: `δ(G,P)=t·Σ_v P_v(a_G(v)+a_{\bar G}(v))`; P-independent iff `a_G+a_{\bar G}` is constant on vertices. Degree potential on `C5⊔K1` gives cycle value `log₂3+log₂4=log₂12` vs isolated value `log₂1+log₂6=log₂6`, so `δ` depends on `P`.

---

## 5. Reproduction

From the campaign root `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`:
```bash
cd runs/round1/pod2_vrana/agents/p2-w09
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json

cd ../../../../..
for cid in P2-W09-GATE-MIRAGE-ALPHAOMEGA P2-W09-FT-REFLECTION-DUPLICATE P2-W09-DEGREE-POTENTIAL; do
  d=runs/round1/pod2_vrana/agents/p2-w09/candidates/$cid
  (cd $d && CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py > output.json)
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
      --manifest $d/manifest.json --json-out $d/gate_result.json
done
```
Expected: mirage exit 0 `passed:true` (v5); `F_t` duplicate exit 2 with the six failed checks above; degree potential exit 2 with only `gate3.C7_below_vartheta`.

**Status vocabulary:** T1–T4 and the affine characterisation are `proved (written proof)`; the mirage numbers, witness residuals, co-homomorphism maps and gate results are `computer-assisted (exact arithmetic)` / deterministic float checks. No candidate is claimed as a Θ(C₇) upper bound.
