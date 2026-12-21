# T-2 lead contribution (`pod1-qinfo`) — obstruction taxonomy and no-survivor kill

**Round:** 2 · **Workstream:** T-2 fresh quantum/non-signaling global functional · **Tree:** `c5f2cc0dd3e255de` · **Shared task:** `task-17`
**Status:** no gate-v7-passing T-2 survivor; precise conditional obstruction theorem + exact gate-v7 failure table for known quantum/NS points.

## Bottom line

No fresh quantum/non-signaling-derived global functional delivered by this subteam in Round 2 passes gate v7 with an all-d proof. Three fresh escape attempts were assigned to the reactivated workers (`p1e-w1`: graph→tensor/Strassen quantum functionals; `p1e-w2`: operator-algebraic/K-theoretic/tracial valuation; `p1e-w3`: almost-quantum/contextual correlation polytopes). Their results and every candidate/kill record are in `../p1e-w1/`, `../p1e-w2/`, `../p1e-w3/` and summarized in `../../ROUND2_REPORT.json` / `.md`.

The lead contribution records the **T-2 obstruction taxonomy** and verifies it on the final 14-key gate v7:

1. **θ-cap lemma.** Any 14-key functional with $\varphi(G)\le\vartheta(G)$ pointwise cannot satisfy Gate 3 on $\overline{C_7}$, which demands $\varphi(\overline{C_7})>\vartheta(\overline{C_7})+10^{-9}$-relative margin. This covers $\vartheta,\vartheta'$ ($=\vartheta$ on gate graphs), $\vartheta^+$, tracial/state-level bounds and every contraction that collapses to $\vartheta$. Closed Buckets 3 and 10.
2. **NS collapse lemma.** Non-signaling zero-error assistance collapses to the fractional packing/clique-cover number: $C_7=7/2$, $\overline{C_7}=7/3$, $C_5=5/2$, $C_9=9/2$, $\mathrm{Pet}=5$. It passes Gates 0–2 and complement duality but fails Gate 3 on $C_7$ ($7/2>\vartheta(C_7)$). Closed Bucket 1. (No reuse of this route is claimed as fresh.)
3. **Entanglement-sound dilemma.** If a normalized strong-product-submultiplicative functional is an upper bound on the entanglement-assisted zero-error capacity, $\varphi(G)\ge\Theta_*(G)$ for all $G$, then $\varphi(C_7)<\vartheta(C_7)$ implies $\Theta_*(C_7)<\vartheta(C_7)$ — a strictly harder open problem. Thus a T-2 survivor must either prove a new entanglement-assisted bound below $\vartheta$ on $C_7$ (or a new resource monotone that does so) or be **entanglement-unsound**. Closed Buckets 2, 3, 10, 28 for the known sound methods.
4. **Rank wall for the known unsound escape.** Algebraic rank/Haemers/minrank functionals over every field/division ring satisfy $\varphi(C_7)\ge7/2>\vartheta(C_7)$ (Buckets 2,16,28), so the known entanglement-unsound escape also fails Gate 3 on $C_7$.

**Conclusion:** T-2 has no survivor among the tested/known quantum/non-signaling classes. A survivor must be a genuinely new spectral point that is **not θ-capped**, **not fractional-packing**, **not rank/Haemers**, and escapes the soundness dilemma (either entanglement-unsound non-rank or proves $\Theta_*(C_7)<\vartheta(C_7)$). Nothing in the Round-2 T-2 work proves such a point exists.

## Exact numbers and gate-v7 failure table

Exact target values recomputed at 70-digit Decimal precision:
- $\vartheta(C_7)=3.317667207394095392733\ldots$, $\vartheta(\overline{C_7})=2.109916264174742382844\ldots$, product $=7$ exactly (residual $<10^{-69}$ here; exact $\mathbb Z[\rho]$ identity in Round 1).
- $\vartheta(C_9)=4.360089581434065\ldots$, $\vartheta(\overline{C_9})=9/\vartheta(C_9)=2.064177772475912\ldots$, $\vartheta(\mathrm{Pet})=4$ (vertex-transitive, $\alpha=4$).
- Jump coordinates: $j_\vartheta=0.1452066772\ldots$, $\bar j_\vartheta=0.0771857441\ldots$, sum $=\log_2(7/6)$.

Failure table from `script.py` (`output.json`), verified against gate v7 checks:

| Known point | C7 | Cbar7 | Failed gate-v7 checks |
|---|---:|---:|---|
| $\vartheta$ | 3.3176672074 | 2.1099162642 | strict `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta` only |
| $\bar\chi_f$ ($\vartheta$ fractional packing/NS) | 3.5 | 2.3333333333 | `gate3.C7_below_vartheta` only |
| $\alpha$ | 3 | 2 | gate0 C7; gate1 submult C5²/C7²/C7⊠Cbar7; gate2 C5; gate3 Cbar7; complement duality |
| $\lfloor\vartheta\rfloor$ | 3 | 2 | same as α plus gate0 C7 (and `C7_sq=11` passes submult? no: 11>9 fails) |

`alpha` and `floor_theta` fail exactly the same seven v7 checks; `theta` is a genuine spectral point but cannot pass the strict Gate-3 window (it sits at equality); `chi_bar_f` passes all but the C7 strict separation. Hence none of these known points is a T-2 survivor.

## What is proved vs numerical

- **Proved (written):** Lemmas 1–4 are direct consequences of the definitions of gate v7, Vrana complement duality/$f\ge\Theta$? and the established collapses referenced in Round 1/2; stated as conditional all-graph no-go statements.
- **Numerical / exact-check:** the failure table values (70-digit Decimal) and $\vartheta(C_9),\vartheta(\mathrm{Pet})$ values. Product identity is exact algebra; $j$ values are numerical displays.
- **Not claimed:** no new quantum/NS functional, no new gate-passing candidate from the lead, no improvement of $\Theta(C_7)$.

## Files

- `script.py` — standard-library reproducible taxonomy script; no network.
- `output.json` — exact captured stdout.
- `script_stderr.txt` — empty.
- `submission.json` — machine-readable Round-2 contribution record.

## Reproduction

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t2_quantum/contrib/pod1-qinfo
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json 2> script_stderr.txt
```
