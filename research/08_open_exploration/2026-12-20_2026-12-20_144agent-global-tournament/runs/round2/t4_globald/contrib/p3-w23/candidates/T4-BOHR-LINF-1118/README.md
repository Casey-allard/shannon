# T4-BOHR-LINF-1118 — corrected-benchmark finite-level Fourier diagnostic

**Status:** `finite-level numerical diagnostic` (`numerical`; gate-v6 formal pass only). **No $\Theta(C_7)$ bound, no all-d theorem, not a survivor.**

## Object

For a zero-conflict independent set $I \subset \mathbb{Z}_7^d$ of $C_7^{\boxtimes d}$ with $M=|I|$ and indicator $x$ on all $7^d$ vertices, let $\hat x(\chi)=\sum_{v\in I} e^{2\pi i \chi\cdot v/7}$ and

$$B_d(I) = \max_{\chi \ne 0}\frac{|\hat x(\chi)|}{M}.$$

Reported margin: $T_d = \min_{I \in R_d} B_d(I)$ (higher is better), over the **corrected** benchmark records $R_d$ (SYNC_01 E3: the $d=6$ record is $M=1118$, not $1109$):

| d | codes | value |
|---|---|---|
| 4 | M=108 | 0.6846130347527161 |
| 5 | M=367 | 0.6740633834483571 |
| 6 | M=1118 stage25 (`d6_stage25_1118.txt`), M=1118 cycle2 (`d6_stage25_1118_cycle2.txt`) | 0.6438110947933214 (min of 0.6438110947933214 and 0.651090270590329) |
| 7 | M=3670 chiral, M=3686 | 0.6924822313683227 (min of 0.740581320741451 and 0.692482231368323) |

Baselines $(3/7)^d$ at d=5,6,7 are 0.0144583, 0.0061964, 0.0026556; the margin exceeds each baseline by factors ~46.6, ~103.9, ~260.8 (d=4 advisory ratio ~20.3). This is a **finite-level Fourier diagnostic on fixed record codes**; it is not an upper bound on $\Theta(C_7)$ and proves no all-d obstruction.

## Verification performed by `evaluate.py`

- Loads pinned copies under `./data` and checks their sha256 digests against the frozen sources.
- Checks every coordinate is an integer in 0..6 (no silent mod-7 reduction), exact size M and uniqueness.
- Audits zero conflict two independent ways:
  1. rounded FFT autocorrelation over all $3^d$ shift cells (all cells integral within 1e-6; nonzero adjacent-pair count exactly 0) plus Parseval;
  2. exact integer neighbour-membership over all $3^d-1$ nonzero shifts using base-7 encoding.
- Confirms the two $M=1118$ sets are distinct: intersection 718, union 1518 (SYNC_01 E3).
- Scans all $7^d-1$ nonzero characters for the max; $d=7$ uses $7^7=823543$ characters.
- Deterministic; runtime a few seconds (well under the 60 s evaluator timeout).

## Provenance of copied data (`data/`)

| file | sha256 | original location |
|---|---|---|
| `seed_d4_108.txt` | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/` |
| `seed_d5_367.txt` | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` | same seeds dir |
| `d6_stage25_1118.txt` | `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` | `runs/round1/pod4_witness/data/d6_stage25_1118.txt` |
| `d6_stage25_1118_cycle2.txt` | `e66ea0589dfadf592716546e4eef0456afe2bedc4a800e48ce3e61b84f11d1bb` | `runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt` |
| `d7_seed_3670_chiral.json` | `6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806` | `research/04_specialized_attacks/stage25_theta_c7/primal/` |
| `seed_d7_3686.txt` | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/` |

## Reproduce / gate

```bash
cd .../contrib/p3-w23/candidates/T4-BOHR-LINF-1118
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py > output.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error <campaign>/checks/verify_candidate.py \
    --manifest manifest.json --json-out gate_result.json
```

`gate_result.json` is produced by frozen `checks/verify_candidate.py` gate version `2026-12-20-v6`; it reports `passed: true` with no failed checks. A gate pass means "candidate for adversarial verification", not proof. The all-d theorem is absent; this finite-level diagnostic is labelled `numerical`/gate-only and must not be promoted to a survivor.
