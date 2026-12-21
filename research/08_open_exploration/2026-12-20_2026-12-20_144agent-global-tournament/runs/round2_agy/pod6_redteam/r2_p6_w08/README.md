# `r2_p6_w08` — Independent `d=4` Terwilliger SDP Orbit & Block-Size Audit Reference (`C_7^4` and `C_5^4`)

- **Role:** Independent `d=4` Terwilliger SDP block-size sanity checker (`pod6_redteam`).
- **Status:** `computer-assisted (exact arithmetic)` (`is_candidate: false`; audit reference for Pod 3 sync, **not** a $\Theta(C_7)$ upper-bound candidate).
- **Closest Closed Bucket:** **Bucket 27** (fixed-level Terwilliger / Lasserre-$k$ hierarchy is asymptotically locked at $\lim_{d\to\infty} \vartheta_k(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7)$).

## 1. Exact Group & Representation Setup

For odd $n \in \{5, 7\}$ and $V = \mathbb{Z}_n^d$:
- $\operatorname{Aut}(C_n^{\boxtimes d}) = G_d = D_{2n}^d \rtimes S_d$, order $(2n)^d d!$.
- Vertex stabilizer of $0$: $H_0 = \operatorname{Stab}_{G_d}(0) = \mathbb{Z}_2^d \rtimes S_d = B_d$ (hyperoctahedral group), order $2^d d!$.
- Non-neighborhood of $0$: $\overline{N}(0) = \mathbb{Z}_n^d \setminus \{-1,0,1\}^d$, size $n^d - 3^d$.
- Single-coordinate decomposition under $\mathbb{Z}_2 = \{\pm 1\}$:
  - $\mathbb{C}[\mathbb{Z}_n] = E \oplus O$, with $e = \dim E = (n+1)/2$ and $o = \dim O = (n-1)/2$ ($C_7: e=4, o=3$; $C_5: e=3, o=2$).
  - $\mathbb{C}[N_1] = E_1 \oplus O_1$ for $N_1 = \{-1,0,1\}$, with $\dim E_1 = 2, \dim O_1 = 1$.
- Irreducible representations of $B_d$ are indexed by bipartitions $(\lambda, \mu)$ with $|\lambda| + |\mu| = d$ (all real orthogonal, Frobenius–Schur indicator $+1$). By Clifford / Schur–Weyl duality:
  - $m_V(\lambda, \mu) = \operatorname{ssyt}(\lambda, o)\,\operatorname{ssyt}(\mu, e)$,
  - $m_{\overline{N}(0)}(\lambda, \mu) = m_V(\lambda, \mu) - \operatorname{ssyt}(\lambda, 1)\,\operatorname{ssyt}(\mu, 2)$,
  - $m_{V \setminus \{0\}}(\lambda, \mu) = m_V(\lambda, \mu) - \mathbf{1}_{\lambda=\emptyset,\mu=(d)}$,
  - $m_{\overline{N}(0)\cup\{0\}}(\lambda, \mu) = m_{\overline{N}(0)}(\lambda, \mu) + \mathbf{1}_{\lambda=\emptyset,\mu=(d)}$.
- All $B_d$ irreps are real, so Wedderburn gives $\sum m^2 = |X^2 / H_0|$ (ordered) and $\sum \binom{m+1}{2} = |X^2 / (H_0 \times S_2)|$ (symmetric entries).

## 2. Exact `d = 4` Sync-Audit Reference Card (Pod 3)

| Quantity | `C_7^4` | `C_5^4` | Audit Trap if Wrong |
|---|---:|---:|---|
| $\|G_4\| = (2n)^4 \cdot 4!$ | `921,984` | `240,000` | Wrong automorphism group |
| $\|H_0\| = \|B_4\| = 2^4 \cdot 4!$ | `384` | `384` | Dropped sign flips or perms |
| $\|V\| = n^4$, $\|\overline{N}(0)\| = n^4 - 3^4$ | `2,401`, `2,320` | `625`, `544` | Wrong product graph |
| 2-pt $H_0$-orbits on $V$ (`Nbar0`, `B_0 \ {0}`) | `35` (`30`, `14`) | `15` (`10`, `4`) | Wrong 2-pt / Fourier symmetry |
| **Independent 3-multiset vars** $(G_4 \times S_3)$ | **`3,161`** (`1+30+3,130`) | **`214`** (`1+10+203`) | Missing $S_3$ or wrong edge filter |
| All 3-multiset vars $(G_4 \times S_3)$ (fractional $P_4$) | `3,669` | `375` | Conflating fractional $P_4$ vs independent sets |
| $\overline{N}(0)^2$ $S_2$-sym orbits (all / indep / adj-zero / link eqs) | `9,514 / 9,040 / 474 / 5,880` | `674 / 547 / 127 / 334` | Missing edge-zero or $S_3$-linking eqs |
| $V$ Schur–Weyl blocks (`num`, `max`, `sum`, `sum_tri`) | `19`, **`60`**, `507`, `10,491` | `16`, **`20`**, `140`, `980` | Missing odd sector $O$ |
| $V \setminus \{0\}$ blocks for $M^{(1-x_0)}$ (`num`, `max`, `sum`, `sum_tri`) | `19`, **`60`**, `506`, `10,456` | `16`, **`20`**, `139`, `965` | Redundant $x_0(1-x_0)=0$ row |
| $\overline{N}(0)$ blocks (`num`, `max`, `sum`, `sum_tri`) | `19`, **`58`**, `485`, `9,514` | `16`, **`16`**, `118`, `674` | Wrong neighborhood subtraction |
| $\overline{N}(0) \cup \{0\}$ blocks for $M^{(x_0)}$ (`num`, `max`, `sum`, `sum_tri`) | `19`, **`58`**, `486`, `9,545` | `16`, **`16`**, `119`, `685` | Missing corner row/col |
| Total sym PSD cone dim ($M^{(x_0)} + M^{(1-x_0)}$) | `20,001` | `1,650` | Miscounted cone variables |
| $E^4$-only **collapse trap** on $V$ (`num`, sizes) | `5`, `[45, 35, 20, 15, 1]` | `4`, `[15, 15, 6, 3]` | **Collapses identically to $\vartheta^4$** (Bucket 27) |

Full sorted block-size lists (descending):
- **`C_7^4` on $V$ (`19` blocks, max `60`):** `[60, 60, 60, 45, 40, 36, 35, 32, 30, 20, 18, 15, 15, 15, 12, 6, 4, 3, 1]` (`V \ {0}` replaces `35` by `34`).
- **`C_7^4` on $\overline{N}(0)$ (`19` blocks, max `58`):** `[58, 57, 56, 42, 38, 35, 32, 30, 30, 19, 18, 15, 15, 14, 12, 6, 4, 3, 1]` (`Nbar0 U {0}` replaces one `30` by `31`).
- **`C_5^4` on $V$ (`16` blocks, max `20`):** `[20, 18, 16, 15, 15, 12, 9, 6, 6, 6, 5, 3, 3, 3, 2, 1]` (`V \ {0}` replaces one `15` by `14`).
- **`C_5^4` on $\overline{N}(0)$ (`16` blocks, max `16`):** `[16, 15, 14, 12, 10, 10, 8, 6, 6, 5, 4, 3, 3, 3, 2, 1]` (`Nbar0 U {0}` replaces `10` by `11`).
- **`V \ K` clique-localizer check ($K = \{0,1\}^4$, $H_K \cong B_4$):** `C_7^4` has `19` blocks, max `60`, `sum_tri = 10,281`; `C_5^4` has `16` blocks, max `19`, `sum_tri = 910`.

## 3. Full `d = 1..4` Cross-Check Table

| Graph | $\|G_d\|$ | $\|H_0\|$ | `2pt(V)` | `2pt(Nb)` | `B_0 \ {0}` | `V^2/H_0` | `V^3/S_3` | `3pt-ind` | `Nb^2(S_2,all)` | `Nb^2(S_2,ind)` | `V blks(max)` | `Nb(max)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_7^1` | `14` | `2` | `4` | `2` | `2` | `25` | `8` | `4` | `6` | `4` | `2(4)` | `2(2)` |
| `C_7^2` | `392` | `8` | `10` | `7` | `5` | `325` | `73` | `43` | `119` | `96` | `5(12)` | `5(10)` |
| `C_7^3` | `16,464` | `48` | `20` | `16` | `9` | `2,925` | `564` | **`423`** | `1,261` | `1,137` | **`10(30)`** | `10(27)` |
| `C_7^4` | `921,984` | `384` | `35` | `30` | `14` | `20,475` | `3,669` | **`3,161`** | `9,514` | `9,040` | **`19(60)`** | `19(58)` |
| `C_5^1` | `10` | `2` | `3` | `1` | `1` | `13` | `5` | `2` | `2` | `1` | `2(3)` | `2(1)` |
| `C_5^2` | `200` | `8` | `6` | `3` | `2` | `91` | `25` | `9` | `23` | `14` | `5(6)` | `5(4)` |
| `C_5^3` | `6,000` | `48` | `10` | `6` | `3` | `455` | `105` | `48` | `146` | `106` | `9(12)` | `9(9)` |
| `C_5^4` | `240,000` | `384` | `15` | `10` | `4` | `1,820` | `375` | **`214`** | `674` | `547` | **`16(20)`** | `16(16)` |

**Exact `exp129` (`MASTER_OBSTRUCTION_MAP` Bucket 27) anchor reproduced on `C_7^3`:** `423` independent 3-multiset variables, `10` Schur–Weyl blocks on `V`, max block `30×30` (`27×27` on `Nbar(0)`).

## 4. Separation of Claims

- **Proved / Exact (`computer-assisted (exact arithmetic)`):**
  - All orbit counts and Schur–Weyl block sizes for `C_7^{1..4}` and `C_5^{1..4}` agree identically between (1) analytic multiset inclusion–exclusion + hook-content formulae, and (2) independent `B_d` conjugacy-class Burnside + Murnaghan–Nakayama character inner products (with verified character-table orthogonality and Frobenius–Schur indicator `+1`).
  - All Wedderburn identities ($\sum m^2$ and $\sum \binom{m+1}{2}$) hold identically.
  - Exhaustive brute-force orbit enumeration matches identically on `C_7^{1,2}` and `C_5^{1,2}`.
- **Numerical verification:**
  - Explicit matrix isotypic projector constructions on `C_7^{1,2}` and `C_5^{1,2,3}` confirm exact integer traces/ranks matching every block size, with `max_symmetry_err = 0.0`, `max_idempotence_err <= 6.94e-17`, and `resolution_of_identity_err <= 2.78e-17`.
- **Killed / Excluded (not claimed here):**
  - Fixed-level Terwilliger SDP $\vartheta_3(C_7^{\boxtimes d})$ cannot prove $\Theta(C_7) < \vartheta(C_7)$ asymptotically (Bucket 27).
  - Dropping the odd sector $O$ ($E^d$-only reduction: `5` blocks on `C_7^4`, `4` on `C_5^4`) erases $P_4$ adjacency in $\overline{N}(0)$ and collapses back to $\vartheta^d$.
  - No `CLARABEL` SDP solve was run by this seat; Pod 3's `d=4` solver outputs must still pass Gate v8's `CLARABEL` receipt checks at sync.

## 5. Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w08/script.py
```

Runtime: `0.291s`, outputs `output.json` in this directory.
