# r2_p4_w15 — `d=8` `|H|=49` / `|H|=7` Non-Decomposable Quotient Search

**Pod:** `pod4_witness`  
**Status:** `computer-assisted (exact arithmetic)` (`is_candidate: false`, `gate_passed: false` — primal lower-bound independent-set witnesses in $C_7^{\boxtimes 8}$, not an all-$d$ upper bound on $\Theta(C_7)$).

---

## Headline Results vs. Round 1 (`p4_w13`)

| Family (all full-support $\{0..7\}$ in $\mathbb{Z}_7^8$) | Round 1 Best | **Round 2 (`r2_p4_w15`)** | Gain | $M^{1/8}$ |
| :--- | ---: | ---: | ---: | ---: |
| **`|H|=49` irreducible (`nproj ≥ 3`)** | `K=212, M=10,388` (`np=4`) | **`K=231, M=11,319`** (`np=3,4,5,6,7,8`, incl. `[8,2,7]_7` MDS) | **`+931` (`+19` cosets, `+8.96%`)** | **`3.211634`** |
| **`|H|=49` MDS (`nproj=8`, line wts `7^8`)** | `K=204, M=9,996` (`RS`) | **`K=231, M=11,319`** (`irred_L5xI3_np8_MDS_K231.txt`) | **`+1,323` (`+27` cosets, `+13.24%`)** | **`3.211634`** |
| **`|H|=49` non-product shear (`nproj=3`)** | `K=212, M=10,388` | **`K=225, M=11,025`** (`19` slices on `0..3`, `7` adj pairs in $Q_4$) | **`+637` (`+13` cosets, `+6.13%`)** | **`3.201086`** |
| **`|H|=49` decomposable (`nproj=2`)** | `K=225, M=11,025` (`2` pairs) | **`K=225, M=11,025`** (`6` distinct `4+4` pairs; none exceeded `225`) | `0` (confirmed ceiling across all 10 `4+4` pairs + 3 `5+3`) | `3.201086` |
| **`|H|=7` full-support (`14/14` classes)** | `K=1,152, M=8,064` (`(0,7,1)`) | **`K=1,620, M=11,340`** on **all 14/14** classes; **`K=1,650, M=11,550`** on **9/14** classes | **`+3,486` (`+498` cosets, `+43.23%`)** | **`3.219754`** |

*(Context: archived non-full-support `M=10,633`, `Pow8Lower.lean = 12,119`, `Stage21Records.lean = 12,143`, asymptotic threshold `3.2588400662^8 = 12,720.51`, $\vartheta(C_7)^8 = 14,677.85$.)*

---

## Core Exact Construction (Proved — 3 Lines)

**Exact Upper-Triangular Shear Lift Theorem.** Let $H_1 \le \mathbb{Z}_7^{d_1}$, $H_2 \le \mathbb{Z}_7^{d_2}$ be $B_1$-free subgroups with $H_i$-invariant independent sets $I_i = \pi_i^{-1}(C_i)$ of sizes $M_i = |H_i| K_i$. For **any** linear map $W : H_1 \to \mathbb{Z}_7^{d_2}$, define
$$H_W := \{(h_1, W(h_1) + h_2) : h_1 \in H_1,\; h_2 \in H_2\} \le \mathbb{Z}_7^{d_1 + d_2}.$$
Then $H_W$ is $B_1$-free of order $|H_1||H_2|$, and $I_W := \bigcup_{(a,b) \in C_1 \times C_2} ((a, b) + H_W)$ is an exact 0-conflict independent set in $C_7^{\boxtimes(d_1+d_2)}$ of size $M_1 M_2$.

*Proof:* If $((a,b) + (h_1, W(h_1)+h_2)) - ((a',b') + (h_1', W(h_1')+h_2')) \in B_1$, projecting to the first $d_1$ coordinates gives $(a+h_1)-(a'+h_1') \in B_1$, forcing $a=a'$ and $h_1=h_1'$ by independence of $I_1$. Thus $W(h_1)=W(h_1')$ cancels identically, and projecting to the last $d_2$ coordinates forces $b=b'$ and $h_2=h_2'$. $\square$

### Three Instantiations
1. **`|H|=49` irreducible `M=11,319` (`K=231`, `5+3`):** Using the explicit $B_1$-free 3D subspace $L_5 = \operatorname{span}_{\mathbb{F}_7}\{(1,0,0,2,1),(0,1,0,1,3),(0,0,1,3,6)\}$ ($|L_5|=343$, $K_1=7$ cosets of any 2D $H_1 \le L_5$) and $I_3$ ($|I_3|=33$, $H_2=\{0\}$). Choosing $W$ yields full-support irreducible $H_W$ with `M=11,319` for **every** `nproj` $\in \{3,4,5,6,7,8\}$, including the `[8,2,7]_7` MDS code `v1=[6,0,4,3,2,1,1,1]`, `v2=[5,4,4,5,6,0,5,6]`.
2. **`|H|=7` full-support `M=11,340` (`K=1,620`, `4+4`):** $d_1=4$ ($|H_1|=7, K_1=15, M_1=105$ for $[2,2,2,3], [2,3,3,3], [1,2,3,3]$) and $d_2=4$ ($H_2=\{0\}, |I_{108}|=108$). Covers **all 14/14** valid canonical $B_8 \times \mathbb{F}_7^\times$ classes at `M=11,340` (including `(0,7,1)` `deg=6432`, `+3,276` over Round 1's `M=8,064`).
3. **`|H|=7` full-support `M=11,550` (`K=1,650`, `5+3`):** C++ search on $Q_5([2,3,3,3,3]) = C_7^5 / \langle[2,3,3,3,3]\rangle$ ($|Q|=2,401, \deg=240$) broke past `K_5=49` to **`K_5=50, M_5=350`** (`conf=0`), lifting via $I_3$ ($33$) to **`M=11,550`** across **9/14** canonical classes (`(0,3,5)`, `(0,2,6)`, `(0,1,7)`, `(1,1,6)`, `(1,2,5)`, `(1,3,4)`, `(1,4,3)`, `(1,5,2)`, `(2,2,4)`).

*(Bonus structural note: exact Delsarte/Lovász LP on all 4 valid $d=4$ quotients $Q_4(v)$ gives $\vartheta(Q_4(v)) = \vartheta'(Q_4(v)) = \vartheta(C_7)^4/7 \approx 17.3075$; `d=4` `K_4=15` for `[2,2,2,3]`, `[1,2,3,3]`, `[2,3,3,3]`, and `K_4=14` for `[2,2,3,3]`.)*

---

## Proved / Exact / Numerical / Killed

- **Proved (written proof):** Exact Upper-Triangular Shear Lift Theorem (3 lines).
- **Computer-assisted (exact arithmetic):** All **41** exported witnesses in `output.json` (`12` irreducible `|H|=49`, `6` decomposable `|H|=49`, `14` `|H|=7` at `M=11,340`, `9` `|H|=7` at `M=11,550`) pass **Method A** (exact Python big-int coordinate bitmasks over all $M$ vertices directly in $\mathbb{Z}_7^8$, checking all $\binom{M}{2}$ pairs), exact $|H|$, $H \cap (B_1 \setminus \{0\}) = \emptyset$, full support $\{0..7\}$, exact `nproj` / line weights, and exact Cayley degree. All `|H|=49` witnesses and hero `|H|=7` witnesses also pass **Method B** (independent quotient coset-difference check).
- **Numerical / heuristic (not upper-bound proofs):** `K=225` (decomposable `4+4`), `K=231` (`L_5 × I_3` irreducible `|H|=49`), and `K_5=50` ($Q_5(014)$) are lower bounds on those quotient graphs, not certified upper bounds.
- **Not achieved / open:** No `|H|=49` witness exceeded `K=231` (`M=11,319`), no `|H|=49` decomposable witness exceeded `K=225` (`M=11,025`), and `Q_5(014)` did not reach `K_5=51` (`M=11,781`) or `52` (`M=12,012`). All quotients remain below `Pow8Lower.lean` (`12,119`) and `Stage21Records.lean` (`12,143`).
- **Closed-bucket attestation:** Primal lower-bound witness construction (`is_candidate: false`, `gate_passed: false`). Closest map buckets: **1** (primal packing), **18** (Bohr dichotomy), **19** ($2^d$ hole counting). No Bucket 1–37 or Round-2 exclusion family is re-proposed.

## Reproduce Verification

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
