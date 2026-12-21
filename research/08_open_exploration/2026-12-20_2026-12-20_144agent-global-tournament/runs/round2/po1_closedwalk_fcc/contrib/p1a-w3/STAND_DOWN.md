# STAND-DOWN — p1a-w3 PO-1

The lead cancelled further PO-1/PO-2 counterexample search after gate v7 already
refuted `P2-W04-CLOSEDWALK-FCC` by co-homomorphism monotonicity of $\phi$
($P_3\le\bar K_2$, $C_4\le\bar K_2$, $P_6\le\bar K_3$, $P_6\le C_7$).
Search stops here.

The artifacts in this directory were already complete before the stand-down and
remain valid as an **independent additional refutation**:

- exact rational tensor-closure counterexample $C_7\boxtimes C_7$:
  $\sum_{J}b_uc_v=40729/40000>1$ (`witness_C7xC7.json`);
- exact rational co-hom contravariance counterexample $\overline{C_7}\le C_5$:
  pullback mass $979/500>1$ on the independent pair $\{5,6\}$
  (`witness_cohom_Cbar7_C5.json`);
- independent exact verification in `verify_output.json` (both true).

No further computation is planned. See `README.md` for proofs and file list.
