#!/usr/bin/env python3
"""Write README.md and submission.json from saved run records and verifiers."""
import hashlib, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
REC = OUT / "logs/records"
sys.path.insert(0, str(HERE))

with open(OUT / "summaries/search_summary.json") as f:
    S = json.load(f)
with open(OUT / "summaries/uniform_floor.json") as f:
    UF = json.load(f)
with open(OUT / "summaries/theta_seed_meta.json") as f:
    TH = json.load(f)
with open(OUT / "summaries/verify_top.json") as f:
    VT = json.load(f)
with open(OUT / "summaries/engine_validation.json") as f:
    EV = json.load(f)
with open(OUT / "summaries/prior_scan.json") as f:
    PS = json.load(f)
recs = S["runs"]


def best(sel, key):
    sub = [r for r in recs if sel(r)]
    if not sub:
        return None
    return min(sub, key=key)


# best per K for Fo runs (all and fresh excludes warm/lift/prior/w07frame/w01frame/w08/w07psd)
rows_k = []
for K in range(1, 12):
    b = best(lambda r, K=K: r["K"] == K and r["obj"] == "Fo", lambda r: r["Fo"])
    bf = best(lambda r, K=K: r["K"] == K and r["obj"] == "Fo"
              and r["init"] in ("haar", "real", "dft", "clock", "theta", "basis_orth", "m10_random", "m10_dft", "m10_dup"),
              lambda r: r["Fo"])
    rows_k.append((K, b, bf))

# best per init family at K=1
fam = {}
for r in recs:
    if r['K'] == 1 and r['obj'] == 'Fo':
        k = r['init'].split('_')[0] if r['init'].startswith(('prior', 'm10')) else r['init']
        if r['init'].startswith('m10'): k = 'm10_' + r['init'].split('_')[1]
        if r['init'].startswith('prior'): k = 'prior_embed'
        if k not in fam or r['Fo'] < fam[k]['Fo']:
            fam[k] = r

bestFo = S["best_overall_Fo"]
bestRes = S["best_overall_residual"]
# best Fo among Fo-objective runs
bestFoObj = min([r for r in recs if r['obj'] == 'Fo'], key=lambda r: r['Fo'])
bestResFoObj = min([r for r in recs if r['obj'] == 'Fo'], key=lambda r: r['residual_metric'])

lines = []
A = lines.append
A("# qd-p2-w12 — d=11 local-dimension projective / block-frame search (Pod 2, m=11)")
A("")
A("**Agent:** `qd-p2-w12`  **Pod:** `pod2_quantum_lower`  ")
A("**Assignment:** d=11 local-dimension projective and block-frame search  ")
A("**Status:** numerical negative evidence; **no m=11 zero-error ensemble**, **no residual < 1e-12**, no exact Q(zeta7) lift attempted/claimed.")
A("")
A("## Headline verdict")
A("")
A(f"- **{S['n_runs']} bounded runs** (analytic-gradient Adam, exact-sum block-frame parameterisation at Schmidt rank r=11) over projective frames (K=1) and factor ranks s=K=2..11 (K=11 complete for general PSD beta at r=11).")
A(f"- **Best Fo objective:** `Fo = {bestFoObj['Fo']:.6e}` at tag `{bestFoObj['tag']}` (K={bestFoObj['K']}, init `{bestFoObj['init']}`), with independently re-verified `residual_metric = {bestFoObj['residual_metric']:.6e}` (`cross_product_fro_max = {bestFoObj['cross_product_fro_max']:.6e}`, `sum_residual = {bestFoObj['sum_residual']:.2e}`, min eig beta = `{bestFoObj['min_eig_beta']:.2e}`).")
A(f"- **Best residual metric overall:** `{bestRes['residual_metric']:.10e}` at tag `{bestRes['tag']}` (K=11, F2 objective). This is the maximally-mixed / depolarised point `beta_i^u = (1/539) I_11` (Fo = `{bestRes['Fo']:.6f}`); it is the **analytic floor of the direct squared-Frobenius F2 objective**, NOT a code or a step toward feasibility. Analytic value `sqrt(11)/(49*11)^2 = {UF['11']['cross_product_fro_max']:.10e}`; min eig beta `{bestRes['min_eig_beta']:.6e}`.")
A(f"- **Best residual among Fo-objective runs:** `{bestResFoObj['residual_metric']:.6e}` (`{bestResFoObj['tag']}`, Fo=`{bestResFoObj['Fo']:.6e}`).")
A("- **No candidate passes `feasible_numeric_1e-12`**; the smallest verified residual is ~`1.14e-5` (a non-feasible uniform artefact), 7 orders of magnitude above 1e-12. The bracket `10 <= alpha*(C7⊠²) <= 11` is unchanged.")
A("- **Higher factor rank K=2..11 did not lower Fo beyond the K=1 (projective-frame) basin:** fresh random/DFT/clock/theta starts at K>=2 plateau at Fo ~0.21–0.24; classical-m10 warm starts reach ~0.114; lifting the best K=1 candidate to K=2..11 relaxes back to the same K=1 value and does not improve it.")
A("")
A("## Exact formulation and optimiser")
A("")
A("General PSD beta ensemble at Schmidt rank r=11: `beta_i^u >= 0`, `sum_u beta_i^u = rho` (Tr rho=1), `beta_i^u beta_j^v = 0` for `i!=j`, `u~v` (including `u=v`, closed-neighbourhood mask `M`, 49*9=441 ones). Block-frame parameterisation:")
A("")
A("```")
A("Q_i in C^{(49 K) x 11}, Q_i^* Q_i = I_11, theta in R^11, lam = sqrt(softmax(theta))")
A("W_i = Q_i diag(lam),   beta_i^u = (W_i^u)^* W_i^u,   rho = diag(lam^2), Tr rho=1")
A("Fo = 2 sum_{i<j} || M_K o (W_i W_j^*) ||_F^2 = 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v)")
A("F2 = sum_{i<j} sum_{u~v} || beta_i^u beta_j^v ||_F^2")
A("```")
A("")
A("- K=1 is the rank-one-per-site projective-frame ansatz W_i (49x11 complex); K=s is per-site factor rank s; K=11 is complete for general PSD beta at r=11.")
A("- Analytic gradients for Fo and F2 on the Stiefel product were checked by finite differences (relative error 1e-9–1e-11 at K=1,2,3), dense/formula equivalence to 1.3e-15, and residual tools against `common/c7sq.verify_ensemble` (`engine_validation.json`). Optimiser: Adam with polar retraction and exponential/cosine learning-rate decay; bounded stages 350–800 steps (plus 1500-step K=1 continuations).")
A("")
A("## Initialisations tested")
A("")
A("- complex and real Haar Stiefel frames (random); DFT-submatrix frames (49-point DFT columns, random phases); Z7^2 clock-shift character phases on random frames; basis-orthogonal one-hot packing;")
A(f"- Lovász-theta orthogonal representation: solved C7 theta SDP value `{TH['theta_C7_sdp_value']:.9f}` (analytic `{TH['theta_C7_analytic']:.9f}`), rank `{TH['rank_C7_theta']}`, tensor-product 49 vectors in C^9, padded to C^11 with Z7^2 clock phases (`theta_seed_vectors.npz`; max confusable-distinct overlap `{TH['max_nonconfusable_overlap_abs']:.2e}`);")
A("- classical maximum independent-set m=10 warm frames (random / DFT / duplicate 11th message) for K=1..11;")
A("- prior read-only near-candidates: W01 r11 frame, W07 r11 frame, W07 PSD s=2, W08 improved s=2, and best prior rho/beta arrays at r=2..10 padded to r=11 and embedded at K (and K=1 rank-one truncations).")
A("")
A("## Results")
A("")
A("### Best Fo per factor rank K (all inits, Fo objective)")
A("")
A("| K | best Fo | tag | residual_metric | fresh-start Fo (excl. warm/lift/prior/frame) |")
A("|---:|---:|---|---:|---:|")
for K, b, bf in rows_k:
    A(f"| {K} | {b['Fo']:.6e} | `{b['tag']}` | {b['residual_metric']:.4e} | {bf['Fo']:.6e} |")
A("")
A("### K=1 (projective frame) by initialisation family (best per family)")
A("")
A("| family | best Fo | tag | residual_metric |")
A("|---|---:|---|---:|")
for k in sorted(fam, key=lambda k: fam[k]['Fo']):
    r = fam[k]
    A(f"| {k} | {r['Fo']:.6e} | `{r['tag']}` | {r['residual_metric']:.4e} |")
A("")
A("### Direct F2 descent and the uniform-floor artefact")
A("")
A("The F2 objective is minimised at the depolarised (maximally mixed) block-frame point `beta_i^u = (1/(49 r)) I_r`; at r=11 this gives analytically `Fo = 1.8367346939`, `F2 = 3.1611048666e-6`, `residual_metric = 1.1416127544e-5`. Both complex and real F2 runs at K=1,2,5,11 converge to this floor as K increases (K=11 reaches it to ~1e-15), confirming the low residual is an eigenvalue-balancing artefact, not feasibility. The uniform point has nonzero cross products.")
A("")
A("| K | F2 complex res | F2 real res | F2 (complex) | uniform-floor res |")
A("|---:|---:|---:|---:|---:|")
for K in (1, 2, 5, 11):
    bc = best(lambda r, K=K: r['K'] == K and r['obj'] == 'F2' and r['init'] == 'haar', lambda r: r['residual_metric'])
    br = best(lambda r, K=K: r['K'] == K and r['obj'] == 'F2' and r['init'] == 'real', lambda r: r['residual_metric'])
    fl = UF.get(str(K), {}).get('cross_product_fro_max', float('nan'))
    A(f"| {K} | {bc['residual_metric']:.4e} | {br['residual_metric']:.4e} | {bc['F2']:.4e} | {fl:.4e} |")
A("")
A("")
A("### Real vs complex and warm starts")
A("")
A("- K=1 Haar: best complex Fo `2.300e-1`, best real Fo `2.232e-1` (same basin; no complex advantage observed). F2: complex and real both flow to the same uniform floor.")
A("- Classical m=10 warm starts are the best fresh basins: K=1 DFT-warm best Fo `1.0997e-1` (res `1.171e-3`); K=2..11 m10 warms reach Fo `1.119e-1`–`1.140e-1` (K=11: `1.121e-1`, res `1.954e-3`). Lifting the W01-frame K=1 optimum to K=2..11 yields Fo `1.0427e-1` but the same K=1 ensemble (new factor blocks relax to no improvement).")
A(f"- Theta seed (padded Lovász representation) starts with edge cross residual zero and only diagonal cross residual nonzero; after 800 Adam steps best K=1 Fo `2.871e-1` (res `4.06e-3`).")
A("- Prior-embedding at K=1: best padded prior is r=8 (`Fo=1.183e-1`, res `1.787e-3`); r=6,7 also descend to `1.46e-1`, `1.33e-1`. Prior W01 r11 frame continuation gives the best Fo overall `0.104266159` (slightly below W01's stored 0.104420 and W07's 0.106244).")
A("")
A("## Best candidates (independent re-verification)")
A("")
A("| file | K | Fo | F2 | cross_product_fro_max | sum_residual | min eig rho | min eig beta | feasible 1e-12 |")
A("|---|---:|---:|---:|---:|---:|---:|---:|---|")
for d in VT:
    A(f"| `{d['path']}` | {d['K']} | {d['Fo_from_arrays']:.6e} | {d['F2_from_arrays']:.4e} | {d['cross_product_fro_max']:.4e} | {d['sum_residual']:.2e} | {d['min_eig_rho']:.4e} | {d['min_eig_beta']:.2e} | {d['feasible_numeric_1e-12']} |")
A("")
A("Q orthonormality errors are 5.6e-15–5.6e-15; saved betas match reconstructed betas to 0. `rho` trace 1.")
A("")
A("## Honest interpretation and limitations")
A("")
A("- All results are **numerical negative evidence** from finite bounded nonconvex searches; no exclusion proof is claimed. A nonzero Fo/F2 local minimum does not prove m=11 infeasible at d=11, nor at higher rank.")
A("- The reported best residue `1.14e-5` is the uniform-point artefact of the Frobenius residual; the structurally meaningful trace objective Fo stays at >= `0.10427` (far from 0). No candidate approaches `< 1e-12`; no cyclotomic/algebraic lift was possible or claimed.")
A("- Higher factor rank s=K=11 is exact for general PSD beta at Schmidt rank 11, so these searches cover all general PSD ensembles at r=11 up to local optimisation limits; random multi-start may miss narrow basins.")
A("- The bracket `10 <= alpha*(C7⊠²) <= 11` is unchanged. `alpha*(C7⊠²)=11` is not established; this work neither constructs an exact ensemble nor proves infeasibility.")
A("- Real vs complex: same quality of minima; complex did not improve the best Fo or residual floor.")
A("")
A("## Files")
A("")
A("- Scripts: `scripts/d11lib.py` (engine), `scripts/run_search.py`, `scripts/batch_runner.py`, `scripts/plans_batchAB.json`, `scripts/plans_batchC.json`, `scripts/gen_theta_seed.py`, `scripts/betapolish.py`, `scripts/pilot_landscape.py`, `scripts/validate_engine.py`, `scripts/scan_prior.py`, `scripts/uniform_floor.py`, `scripts/aggregate.py`, `scripts/verify_top.py`, `scripts/build_report.py`.")
A("- Outputs: `outputs/logs/records/*.json` (one per run), `outputs/logs/*.log`, `outputs/arrays/*.npz` (Q, theta, lam, rho, betas), `outputs/arrays/best_Fo.npz`, `outputs/arrays/best_residual.npz`, `outputs/arrays/best_Fo_K11_lift.npz`, `outputs/arrays/best_Fo_K11_fresh.npz`.")
A("- Summaries: `outputs/summaries/search_summary.json`, `verify_top.json`, `uniform_floor.json`, `theta_seed_meta.json`, `engine_validation.json`, `prior_scan.json`.")
A("- Logs: `outputs/logs/batchAB_runner.log`, `outputs/logs/batchC_runner.log`, `outputs/logs/verify_top.log`.")
with open(AGENT / "README.md", "w") as f:
    f.write("\n".join(lines) + "\n")

# hashes of key arrays
def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

scripts = sorted("scripts/" + p.name for p in (AGENT / "scripts").iterdir() if p.suffix in (".py", ".json"))
outputs = sorted(str(p.relative_to(AGENT)) for p in (OUT / "summaries").iterdir() if p.is_file())
arrays = ["outputs/arrays/best_Fo.npz", "outputs/arrays/best_residual.npz",
          "outputs/arrays/best_Fo_K11_lift.npz", "outputs/arrays/best_Fo_K11_fresh.npz",
          "outputs/arrays/theta_seed_vectors.npz"]
sub = {
    "agent": "qd-p2-w12",
    "pod": "pod2_quantum_lower",
    "assignment": "d=11 local-dimension projective and block-frame search",
    "claim": ("Bounded numerical search at Schmidt rank r=11 / local dimension d=11 for m=11 zero-error ensembles on C7^2: "
              "134 runs over rank-one-per-site projective frames (K=1, W_i 49x11 complex) and block-frame ensembles "
              "with per-site factor rank s=K=2..11 (K=11 complete for general PSD beta). No m=11 code found; no residual < 1e-12; "
              "no exact lift. Best Fo = 0.104266159 at K=1 (residual_metric 9.1786e-4). Best residual metric overall is "
              "1.1416127545e-5 at K=11, which is the analytic maximally-mixed F2 attractor beta_i^u=(1/539)I_11 (Fo=1.836735), "
              "not a feasible candidate. Higher factor rank did not improve the K=1 basin. alpha*(C7^2) remains in {10,11}."),
    "status": "numerical (no witness; no <1e-12 candidate; no exact lift)",
    "best_residual": float(bestRes["residual_metric"]),
    "best_residual_note": ("uniform depolarised F2 attractor at analytic floor sqrt(11)/(49*11)^2; Fo=1.836735; not a code; "
                           "min_eig_beta=%.3e; sum_residual=%.3e" % (bestRes["min_eig_beta"], bestRes["sum_residual"])),
    "best_Fo": float(bestFoObj["Fo"]),
    "best_Fo_residual_metric": float(bestFoObj["residual_metric"]),
    "best_Fo_tag": bestFoObj["tag"],
    "best_Fo_npz": "outputs/arrays/best_Fo.npz",
    "best_residual_tag": bestRes["tag"],
    "best_residual_npz": "outputs/arrays/best_residual.npz",
    "n_runs": S["n_runs"],
    "feasible_numeric_1e-12_count": 0,
    "scripts": scripts,
    "outputs": outputs,
    "files": arrays + ["README.md", "submission.json",
                       "outputs/summaries/search_summary.json",
                       "outputs/summaries/verify_top.json",
                       "outputs/summaries/uniform_floor.json",
                       "outputs/summaries/theta_seed_meta.json",
                       "outputs/summaries/engine_validation.json",
                       "outputs/summaries/prior_scan.json"],
    "notes": ("All runs use block-frame Q_i in C^{(49K)x11}, Q_i^*Q_i=I, lam=sqrt(softmax(theta)), "
              "beta_i^u=(W_i^u)^*W_i^u, rho=diag(lam^2), objective Fo (trace) or F2 (squared Frobenius). "
              "Seeds: complex/real Haar, 49-point DFT, Z7^2 clock-shift, basis-orthogonal, Lovasz-theta C7 tensor "
              "padded C^9->C^11 with clock phases, classical m=10 warm starts, prior r=2..10 embeddings, "
              "W01/W07 r11 frames, W07 PSD s=2 and W08 improved s=2. F2 descent converges to the uniform "
              "beta_i^u=(1/539)I_11 artefact (residual 1.1416127545e-5); Fo stays >= 0.104266. "
              "Independent verification: scripts/verify_top.py using common/c7sq.verify_ensemble on reconstructed Q,theta. "
              "No exact cyclotomic/algebraic lift attempted because no candidate is near the 1e-12 threshold. "
              "No subagents were spawned; rounds stayed isolated; all writes are inside this agent directory.")
}
with open(AGENT / "submission.json", "w") as f:
    json.dump(sub, f, indent=2)
print("wrote README.md and submission.json; n_runs", S["n_runs"])
