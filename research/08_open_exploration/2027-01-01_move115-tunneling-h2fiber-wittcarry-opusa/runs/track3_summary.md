# Move 115 Track 3 Run Summary (`S3` Upper — Opus Thm A Mixed-Size Completion on $C_5^{\boxtimes 4} \boxtimes G_{27}$)

- **Verifier:** [`checks/check_track3_opusa_mixed.py`](../checks/check_track3_opusa_mixed.py) (exit `0`, single-threaded `-B -W error`, `dim <= 500`, `size <= 250_000`, zero `sympy`/`ortools`/`multiprocessing`).
- **Curated JSON:** [`data/track3_opusa_mixed.json`](../data/track3_opusa_mixed.json) (`status: "PASS"`, `allow_nan=False`).
- **Full Technical Dossier:** [`phase1_moves/TRACK3_OPUSA_MIXED_S3.md`](../phase1_moves/TRACK3_OPUSA_MIXED_S3.md).

## Key Verified Outcomes

1. **`M115.T3.1` (`computer-assisted (exact arithmetic)`):** Certified exact $G_{27}$ IS census (`2,764` total = `1` empty + `2,763` non-empty across `7` $W(E_6)$ orbits: `{1:27, 2:216, 3:720, 4:1080, 5e:432, 5m:216, 6:72}`), exact cross-size compatibility degree matrix $\mathcal{G}_{s,s'}(G_{27})$, exact remainder graphs (`Clebsch, Petersen, C_6, P_3, K_1`), Berkowitz/CRT/Sturm spectral kernel ($C_5, C_7, \operatorname{rk}(I-G_{27})=7, \operatorname{rk}(I-\mathrm{Clebsch})=6, C_7^{\boxtimes 2}$), and exact `21`-dim $E_1$ vector representation for $\mathcal{I}_2$ (`2.22e-16` residual).
2. **`M115.T3.2` (`proved (written proof, independently reviewed)`):** Unconditionally closed **ALL** $n_1 = 0$ mixed-size `{2,3,4,5,6}` codes on $C_5^{\boxtimes 4} \boxtimes G_{27}$ at **$|I| \le 174 < 175$**, and proved the global mixed-size inequality
   $$\frac{961}{1250} n_1 + 2 n_2 + \frac{25}{8} n_3 + \frac{9}{2} n_4 + \frac{15583}{2500} n_{5e} + \frac{3501}{500} (n_{5m} + n_6) \;\le\; \frac{3501}{20} = 175.05$$
   via the `324`-orbital $W(E_6)$ coherent algebra (`<= 10 x 10` Wedderburn irreps), exact integer PSD (`H_int` symmetric, Neumann `0.61721158 < 1`, `P_int` strictly diagonally dominant in exact Python `int` with 25-digit margin), and zero-overhead Hilbert extension to `{5e, 5m, 6}`, forcing **$n_1 \ge 1$** for $|I| \ge 175$ and **$n_1 \ge 5$** for any $|I| \ge 176$ Opus Theorem A counterexample.
3. **`M115.T3.3` (`computer-assisted (exact arithmetic)`):** Certified optimal `25`-vertex homomorphism $C_5^{\boxtimes 2} \to \overline{G_{27}}$, closed Orbits `7..11` of $C_5^{\boxtimes 2} \boxtimes G_{27}$ for $\ge 32$, classified all `116` order-5 IS subgroups $H_5 \le \mathbb{Z}_5^4$ into `4` quotient classes (`deg 44:12, 62:48, 70:32, 72:24`, all $\alpha(Q_{125}) = 5$), and evaluated the combined 625-fiber LP at `200.0` (`n_1 = 162.034`).
4. **`M115.T3.4` (`computer-assisted (exact arithmetic)`):** Discovered and verified **new non-subgroup pure `1`-set codes of size `150`** (`n_1 = 150`, `0` conflicts) on $C_5^{\boxtimes 4} \boxtimes G_{27}$ lifted from `30`-vertex `1`-sets on `Q_125` (`deg = 70` $H_5=\langle(1,1,1,2)\rangle$ and `deg = 72` $H_5=\langle(1,1,2,2)\rangle$), alongside `150v` `6`-set and `13v` `[2,3,3,1,4]` witnesses; sparse `HiGHS` LNS saturates at `150`.
5. **`M115.T3.5` (`computer-assisted (exact arithmetic)`):** Full A3 Calibration Gauntlet & dual-solver (`CLARABEL` + `SCS`) verification passed cleanly (`PASS`).

- **Cross-family `agy` council:** Isolated `mktemp -d` runs completed `gemini-4-neon-low` and `claude-opus-5-5-low` (`88s`, temp dir removed immediately, zero raw transcripts in Git); both independently verified the Schur-complement $e_0$ handle (`R^{2044}`), `5e` safety, and Schur-product pullback.
