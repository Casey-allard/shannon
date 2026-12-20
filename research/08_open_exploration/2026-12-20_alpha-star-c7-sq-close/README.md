# Degree-3 NPA-2 and clique-defect attack on alpha*(C7 strong-square)

| Field | Value |
| :--- | :--- |
| Status | **closed** — both prongs completed; neither settles alpha*(C7^2) |
| Started | 2026-12-20 |
| Question | Can the symmetry-reduced degree-3/NPA-2 SDP or the clique-defect Gap Lemma settle alpha*(C7^2)=10? |
| Final verdict | **Still open in this campaign:** `10 <= alpha*(C7^2) <= 11`. No certified exclusion of m=11 and no m=11 code constructed/found. The exact degree-3 SDP has a numerically positive-p near-feasible pseudo-moment witness at m=11; the Gap Lemma remains unproved. |
| Baseline | commit `a85f4e8b`; previous campaign [`2026-12-20_alpha-star-c7-sq`](../2026-12-20_alpha-star-c7-sq/README.md). No literature/source or level-1 audit was redone. |
| Scope | CLMW/unrestricted ensemble form: finite-dimensional PSD `H`, `A_i^u`, `Tr H=1`, `sum_u A_i^u=H`, `A_i^u A_j^v=0` for `i!=j`, `u≃v`. General POVMs and non-uniform `H`; no idempotence, commutation with H, or H=I/d is imposed. |

## 0. Bottom line

1. **Prong 1 — exact NPA-2/degree-3 SDP:** the full `Aut(C7^2)`/`S_m` reduction is implemented and independently checked. It has **392 parameter slots** (389 free after the three closed-orbit `b` zeros), ten localizing PSD blocks with orders `[21,10,6,3,12,6,12,6,24,12]` (same multiset `21,6,12,12,24,10,3,6,6,12`, sum 112), plus the two degree-2 blocks of orders 50 and 49. Full unreduced reconstructions at m=2,3,11 agree to `~1e-13` or better.
2. **m=10 is feasible** (classical Hales 10-code; SDP found p≈1/49, S≈p, all blocks PSD within solver tolerance).
3. **m=11 is not certified excluded.** Unscaled CLARABEL max-p ended in `NumericalError`, which is not an infeasibility certificate. SCS at fixed p=0.0005 returns a positive-p **numerical pseudo-moment witness**: smallest block/lifting eigenvalue `-1.92e-9`, maximum equality residual `3.82e-13`, smallest `a_d=+1.23e-10`, smallest `b_d=-1.49e-13`. Its full 540×540 moment and localizing matrices have minimum eigenvalues `-1.66e-12` and `-1.92e-9`. It is not an exact feasible point and is not an actual code. At p=0.001 the minimum eigenvalue worsens to `-1.53e-8`; scaled CLARABEL p=0.001 is `optimal_inaccurate` with a worse negative eigenvalue. No dual certificate, no exact rational witness, and no certified threshold `m*` were obtained.
4. **Clique-localizing constraints do not add a new test at this level.** For a 2×2 clique Q, `B=A_i(Q)` is a sum of sites; localizing by `B` or `H-B` is the sum of the already imposed site localizers, and `A_i(Q)A_j(Q)=0` is a sum of already imposed zero-product pairs. Everything was verified numerically on the witness. A genuinely new clique constraint needs degree-4 moments, which are outside this degree-3 SDP.
5. **Prong 2 — Gap Lemma:** the exact reduction is unchanged: `D:=sum_Q d(Q)=n^2-4m`, and the desired bound is `D>=9`. The theta bound gives only `D>=5`, so the whole remaining claim is **“D=5 is impossible for n>=7”** (at n=5 Hales attains D=5; Hales has D=9 at n=7,9 and 13 at n=11). We prove a new local lemma `psi(Q):=||H^{1/2}-V_Q^{1/2}||_2^2 <= d(Q)` even for indefinite `R_Q`, and refute the candidate `||R_Q||_1 <= 2 d(Q)` by an explicit local witness (ratio ≈16.97). A PSD-only lift yields only the trivial `m<=n^2/4`. The global `D>=9` and stronger `sum_Q psi(Q)>=9` remain open; no counterexample to either was found.
6. **Overall:** neither 10 is proved nor 11 is witnessed. The main new positive outputs are the exact verified NPA-2 reduction, the m=10 calibration, the numerical near-feasible m=11 pseudo-moment with full residuals, the proof that clique-sum localizers are redundant here, the local `psi<=d` lemma, and the sharpened statement that only D=5 separates the target from theta.

## 1. Exact SDP, normalization, and validation

Files: [`checks/npa2_sdp.py`](checks/npa2_sdp.py), [`results/npa2_sdp.json`](results/npa2_sdp.json), [`notes/npa2_sdp.md`](notes/npa2_sdp.md). Independent verifier: [`checks/npa2_verify.py`](checks/npa2_verify.py), [`results/npa2_verify.json`](results/npa2_verify.json), [`notes/npa2_verify.md`](notes/npa2_verify.md).

No partial scaling was used. Unlike the old level-1 feasibility trick (`S=1`, `p` omitted), the localizing matrix mixes degree-1/2/3 moments. The final script keeps `M00=1`, `p` and `S` free, and imposes only true unrestricted-E consequences:

```
p>=0, a_d>=0, b_d>=0, Np<=1,
b_d=0 on pair orbits (0,0),(0,1),(1,1),
S_a:=sum_d n_d a_d = S_b:=sum_d n_d b_d =: S,
S<=p,            (N S=tau(H^2)<=tau(H)=N p, because 0<=H<=I)
a_d<=S, b_d<=S   (tau(A_a A_b)<=tau(H A_b)=S).
```

The missing level-2 equality `S_a=S_b` and the stronger `S<=p` were caught in independent verification and added; the earlier weaker `S<=Np` was discarded. The exact linear equality rank is 27 = 3 closed-orbit `b` zeros + 1 level-2 row + 23 independent third-moment sum identities.

The group D4 (signed coordinate permutations fixing 0) has multiplicities `(10,3,6,6,12)` on C7². The E block is split using the `+i` eigenspace of the rotation (`Q_E† L Q_E`, 12 columns); 1D character projectors give the other blocks. Full unfactored M/L reconstruction at m=2,3,11 matches: orthogonal-basis error `<=2.2e-15`, spectrum error `<=4.0e-13`, off-block leakage `~1e-15`, Hermiticity error 0. The verifier shares no code and independently rediscovered every count, block, equality, and full-matrix projection; 38 checks, 38 PASS.

## 2. Prong-1 numerical result and exact threshold status

- **m=10:** feasible. CLARABEL (`optimal_inaccurate`) gives `p=0.02040816326787≈1/49`, `S-p≈7.6e-11`, sum residual `6.3e-13`, all blocks PSD within `1e-8`; full `M_2` and `L` minima `7.1e-14` and `-4.3e-13`. This is the expected classical Hales calibration.
- **m=11 — no certificate:** unscaled CLARABEL max-p hits `NumericalError` after ~10 s. SCS fixed `p=0.0005` gives the best near-feasible pseudo-moment described above. The full 540×540 witness is saved as `m11.fixed_p_SCS["0.0005"].x_vector`; independent reconstruction confirms every reported residual. SCS p=0.001 is worse (`E_triv` minimum `-1.53e-8`), and scaled CLARABEL p=0.001 is `optimal_inaccurate` (`-1.09e-6`). No exact dual, rational certificate, or infeasibility certificate was found.
- **Threshold `m*`:** no certified continuous threshold exists from these runs. m=10 is feasible; m=11 is only numerically near-feasible. The solver failure cannot be turned into a bracket, and SCS max-p runs were inaccurate. Thus the exact verified threshold in Prong 1 is **not established**; the campaign gives no upper bound below 11.
- The pseudo-moment witness is **not** a POVM/operator tuple and proves nothing about existence of an 11-message code. Conversely, because it violates PSD only by `~1e-9`, it is numerical evidence that the degree-3 localizing relaxation is too weak to certify 10, not a proof that the true alpha* is 11.

## 3. Clique localizers (tested, structural redundancy)

For `Q={(0,0),(0,1),(1,0),(1,1)}` and `B=A_i(Q)=sum_{u in Q} A_i^u`:

- localizing by `B` gives `sum_{u∈Q} L_{A_i^u}`, a sum of already imposed site localizing matrices (all sites are conjugate under `S_m x Aut`);
- localizing by `H-B` is the complementary sum over sites outside Q;
- `A_i(Q)A_j(Q)=sum_{u,v∈Q} A_i^u A_j^v=0` is a sum of already imposed zero-product relations.

On the p=0.0005 witness the four site localizers and the clique sum have the same tiny solver residual; every third moment with a clique zero-pair is exactly 0.0. Therefore no new independent PSD constraint is added at degree 3; any stronger clique localizing test needs degree-4 moments.

## 4. Prong-2: Gap Lemma attack

File: [`notes/gap_lemma.md`](notes/gap_lemma.md), [`checks/gap_probe.py`](checks/gap_probe.py), [`results/gap_probe.json`](results/gap_probe.json).

- **Proved/local:** `d(Q)=Tr(H-Σ_i A_i(Q))>=0`, `D=Σ_Q d(Q)=n^2-4m`; and the new
  `psi(Q)=||H^{1/2}-V_Q^{1/2}||_2^2 <= d(Q)`. Proof: orthogonal supports give `V_Q^{1/2}=Σ_i A_i(Q)^{1/2}`; `A_i(Q)<=H` plus operator monotonicity of `sqrt` gives `A_i(Q)^{1/2}<=H^{1/2}`; expand the Hilbert–Schmidt norm. This works even when `R_Q` is indefinite, and avoids any invalid `|D|<=S` step.
- Also proved `Tr(R_Q)_+<=1`, `Tr(R_Q)_-<=1-d(Q)`, `||R_Q||_1<=2-d(Q)`.
- **Refuted candidate:** `||R_Q||_1 <= 2 d(Q)` is false. 174/15000 local samples violate it; the stored worst d=2 rank-1 example has `d=0.002801589`, `||R||_1=0.047535493` (ratio 16.97).
- **Why n=5→5 and n=7→9:** Beigi/theta gives `D>=n²-4theta²`; for odd n>=5, `floor(theta²)=(n²-5)/4`, so `D>=5`. Since `D≡1 mod 4`, values below 9 are only 1 and 5; theta already excludes 1. Hales gives D=5 at n=5, D=9 at n=7,9, D=13 at n=11. The target is exactly exclusion of the theta-floor value D=5 for n>=7.
- **Lift:** operator concavity gives `Σ_Q psi(Q)>=(n-2√m)²`; with `psi<=d` this yields only `m<=n²/4`, not an improvement. The scalar/fractional clique relaxation admits m=12, D=1 at n=7, so scalar constraints alone cannot prove the Gap.
- **Uniform-H benchmark:** `H=I/d` with general POVMs is maximally entangled with general POVMs, not projective `alpha_q`. Projective case is known 10 at n=7 (and 18 at n=9). Naimark dilation destroys maximal entanglement, so no reduction to `alpha_q` follows. No uniform-H proof was completed.
- **Open targets:** W1 `Σ_Q d(Q)>=9` for odd n>=7; W2 stronger `Σ_Q psi(Q)>=9`. Neither proved nor refuted here.

## 5. Claims ledger

| Claim | Status | Evidence / independent check |
| :--- | :--- | :--- |
| `alpha*(C7^2) in {10,11}` after this work | **open / verified bracket** | 10 classical; 11 only from theta; no new upper bound. |
| Exact 392-slot, ten-block degree-3 NPA SDP | proved/verified reduction | verifier 38/38 PASS; full m2/m3/m11 reconstruction; independent coefficients match to 5e-14. |
| m=10 feasible calibration | numerical + classical existence | CLARABEL p≈1/49, full blocks within tolerance; Hales code. |
| m=11 excluded by degree-3 SDP / dual certificate | **not obtained** | CLARABEL NumericalError; no dual. |
| m=11 positive-p near-feasible pseudo-moment | numerical only | SCS p=0.0005; min eig -1.92e-9; full M/L checks; independent rebuild matches. Not a code. |
| Clique localizing test adds a new constraint | **refuted structurally** | sum of site localizers / zero products; degree-4 needed. |
| Gap `sum_Q d(Q)>=9` for odd n>=7 | open; not proved | no counterexample; sharpest global bound remains D>=5 from theta. |
| Local `psi<=d`; `||R||_1<=2-d` | proved here, independently audited | PSD-only proof; 15k samples pass; gap note. |
| `||R_Q||_1<=2d(Q)` | refuted | explicit d=2 witness; ratio 16.97. |
| Clique defect D=5 attained at n=5, D=9 at n=7 via Hales | arithmetic verified | gap probe; exact arithmetic. |
| Uniform-H general POVM reduction to alpha_q | not established | Naimark dilation does not preserve maximal entanglement; labels separated. |
| A certified continuous threshold m* | **not established** | no bisection bracket; solver failure not a certificate. |

## 6. Reproduction and all files

From this campaign directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B -W error checks/npa2_sdp.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B -W error checks/npa2_verify.py --independent-sdp

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B -W error checks/gap_probe.py
```

`npa2_sdp.py` takes about 36 s CPU and writes `results/npa2_sdp.json`; `npa2_verify.py --independent-sdp` performs its separate structural and SDP audit and writes `results/npa2_verify.json`; `gap_probe.py` writes `results/gap_probe.json`. No GPU is used. [the previous campaign audit](../2026-12-20_alpha-star-c7-sq/notes/independent_audit.md) is the baseline audit; the closing independent audit of this campaign is [`notes/final_audit.md`](notes/final_audit.md).

## 7. Closing summary / next steps

No corridor status changed: alpha*(C7^2) remains in {10,11}. The degree-3 localizing/first-level NPA-2 relaxation is numerically too weak at m=11 and adds no clique-sum localizer beyond the site ones. The next useful attempts are:

1. degree-4 moments or localizing by a degree-2 clique/correlation polynomial, with the same symmetry reduction and a numerically stable phase-I/PSD formulation;
2. a well-conditioned exact/interval dual certificate or exact rational primal witness, since CLARABEL is numerically unstable at m=11 and SCS only gives `~1e-9` negative eigenvalues;
3. prove or refute W1/W2 (or another global protocol inequality beyond theta), noting the scalar relaxation permits m=12;
4. if an actual m=11 operator/POVM code is sought, use the near-feasible moment witness as a guide only — it is not an operator tuple and no code was extracted.
