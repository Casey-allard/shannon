# Six payload letters and one physical check in the archive

Stage 22 exhibits **3,684 distinct six-letter inputs**, each with exactly one seventh letter. The resulting seven-letter words form an independent set in $C_7^{\boxtimes7}$. Its input domain occupies 3,684 of the $7^6=117,649$ possible six-letter strings. The theorem `thm_A2_func_c7_pow7_ge_3684` explicitly states both independence and injectivity of projection onto the first six physical coordinates. The highest unrestricted seven-coordinate count located in the archive is 3,686, achieved by two different stored constructions. This is a lower bound on the finite independence number. [Stage 22 theorem](../../../../02_discovery_stages/stage22/lean_proto/Stage22C2.lean) · [Stage 22 physical rows](../../../../02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func.txt) · [Stage 22 campaign and second construction](../../../../02_discovery_stages/stage22/cycle2/wedge_a_c2.md) · [Bundled Gao witness and attribution](../../../../../external/c7_proof_bundle/THEOREM_LEDGER.md)

## What the receiver can see

For two different legal inputs $u,v$ that are confusable in each of their six positions, a valid check must satisfy $f(u)-f(v)\in\{2,3,4,5\}\pmod7$. Equivalently $f$ is a graph homomorphism from the induced physical confusability graph on the legal inputs to the complement heptagon. There are exactly **23,720** such unordered input pairs in the 3,684-word example. A binary observation box $z-\{0,1\}^6$ is a clique of mutually confusable inputs. Its possible checks must be pairwise separated on $C_7$, so it can contain at most three messages. In particular, just one such box already rules out an encoder accepting all 64 corners of every box, as an encoder accepting all $7^6$ strings would have to do.

| Stored witness | Messages | Distinct literal six-letter inputs | Inputs admitting two stored checks | Observation boxes with 0 / 1 / 2 / 3 messages |
|---|---:|---:|---:|---|
| Stage 22 function | 3,684 | 3,684 | 0 | 8,657 / 24,613 / 41,974 / 42,405 |
| Stage 22 release from that function | 3,686 | 3,669 | 17 | 8,614 / 24,722 / 41,757 / 42,556 |
| Bundled Gao twisted $5+2$ | 3,686 | 3,245 | 441 | 21,693 / 13,502 / 24,960 / 57,494 |

No literal input in the table admits three stored checks. The 3,684-word witness has 28, 27, 26, 27, 764, 554 and 0 doubled inputs when deleting each of the seven axes in order. The corresponding minima across axes for the two unrestricted 3,686-word witnesses are 17 and 40. Thus neither unrestricted set becomes a function by simply choosing a different physical axis for its output. These counts concern the stored coordinates. [Stage 22 release rows](../../../../02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_release_from_func.txt) · [Gao rows](../../../../../external/c7_proof_bundle/certificates/witness_k7_3686.json) · [All projection histograms](archive_result.json)

## How much freedom is there in the check?

The 3,684-row table cannot be a sum of six single-letter functions, even allowing an injective relabeling of the check into an abelian group first. Hold the last five input letters at $(0,4,0,6,6)$ and change the first from 0 to 3. The two output checks are 4 and 0. With the last five instead held at $(6,4,5,4,2)$, the same change gives 6 and 0. The two group differences could agree only if the relabeling identified 4 with 6. This is a four-word certificate of a genuine interaction between input positions.

On the specified input domain, form an undirected graph of all physically valid assignments of check letters. A move changes the check at exactly one input. The archived assignment belongs to a component of exactly **three** assignments. All positions stay fixed except $(5,6,1,4,6,1)$, where the check may be 0, 5 or 6. The replay tests every check at every input at each reached assignment until the component is exhausted. Applying the 14 rotations and reflections of the output heptagon gives **14 disjoint components of three assignments**. Indeed the fixed inputs use all seven check values, so two different output symmetries cannot agree on all those inputs. This supplies at least 42 valid tables of the archived size; other single-change components are not classified.

A second finite optimization allows rows from either the archived function or its 3,686-word release. Their union contains 4,589 rows. **The maximum single-valued independent choice from the entire union is exactly 3,684.** Pair each of the 905 release-only rows with a different function row that it conflicts with physically or whose six-letter input it repeats. The checker finds a matching covering all 905 and verifies each pair independently in the original coordinates. At most one row from each pair can be used. All remaining rows together give the upper bound, and the original table attains it. This bound concerns the union of these two finite sources.

## Signed-sum layers on the stored rows

For each fixed word bank, take the best counts after allowing all physical sign choices in $\sigma=\sum_{i=1}^7\varepsilon_i x_i$, all additive offsets, and prescribed spacings of the two allowed residues. Global negation leaves the optimum unchanged, so 64 sign patterns suffice. These are exact maxima among unchanged stored words.

| Bank | One residue | Two at distance 1 | Two at distance 2 | Two at distance 3 |
|---|---:|---:|---:|---:|
| Stage 22 function | 581 | 1,096 | 1,108 | 1,126 |
| Stage 22 release | 578 | 1,097 | 1,122 | 1,132 |
| Gao twisted $5+2$ | 616 | 1,177 | 1,128 | 1,209 |

For the function, signs $(+,-,+,-,+,-,+)$ and residues $5,1$ attain 1,126. Permitting new check digits or entirely new inputs is a different optimization. The companion experiment includes a 3,024-word physical construction inside two layers. Run `python3 -B research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_wrappers/check_archived.py` from the repository root to reproduce the counts, matching and three-assignment component. [Integer replay](check_archived.py) · [Machine-readable results](archive_result.json) · [Constructing and retiming two-layer codes](TWO_LAYER_EXPERIMENT.md) · [Fixed checksum upper bound](CHECKSUM_THETA.md)

A later complete-coset construction gives 3,430 words in two sum layers at distance three. Every coordinate can act as its computed check, and 15 choices of two output coordinates are recoverable from the other five. This improves the 3,024-word two-layer construction while remaining below the archived 3,684-word unrestricted check-function count. The ten-coset maximum holds for the accompanying four-family census. [Independent two-layer replay and scope](../../synth/cycle3_cosets/README.md)
