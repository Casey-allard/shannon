# Full-program review — reader brief

## Purpose

The owner has asked for a complete review of everything this program has produced on the Shannon capacity
of the 7-cycle, Θ(C₇), before a new method-design session. Earlier sessions relied on summaries and an
index and repeatedly missed or mis-stated prior work. **This review is done by reading the material itself.**
You are one of about eighteen readers; each owns a partition. Together the digests must cover everything.

Current certified state: 3.2588407547 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074. Whether Θ = ϑ or Θ < ϑ is open.

## What to do

1. List every file in your partition (`git ls-files <path>` from `/home/callard/shannon`, or `find` for
   paths outside the repo). Record the counts by type.
2. **Read every Markdown and text document in full**, in chronological or numerical order. Do not rely on
   executive summaries, titles, or the handoff documents to tell you what a file says. For code, proofs
   in Lean, and data files: read enough of each to state what it computes or proves and what its result
   was; you need not read large data files line by line.
3. As you go, append to your digest file. Do not hold everything until the end: your context will be
   compacted, and the digest on disk is what survives.
4. Do not modify anything outside your digest file. No commits, no branches. Run nothing heavy; small
   read-only commands are fine.

## What the digest must contain

Write `research/06_socratic_steps/socratic_step19_blackboard/review/<your file name>`. Use these sections.

1. **Coverage.** Paths read, file counts, and an explicit list of anything you did not read and why.
2. **Chronological account.** For each stage, cycle, generation or step in your partition: what question
   it asked, what it did, and what came out. A few lines each, in plain language.
3. **Results that stand.** Every theorem, lemma, exact identity, certified number or classification, with:
   the statement (precise enough to reuse), its verification tier as the source states it (Lean-certified,
   independently audited, proved on paper, numerical, conjectural), and the file path.
4. **Mechanisms tried and how each ended.** For every attempted route to an upper bound, a lower bound,
   or a structural theorem: the idea, and the *exact* reason it stopped — the hidden assumption that
   failed, or that it was simply never finished. Distinguish "proved impossible" from "abandoned".
5. **Unfinished threads and stated open questions.** Anything the source says is open, promising, or
   "next", and anything that was dropped without a stated reason. Quote the path.
6. **Things that later documents get wrong or omit.** If a summary, handoff, seal table or registry
   overstates, understates or drops something you read in the primary files, say so with both paths.
7. **Ideas worth a second look.** Your own judgement, clearly marked as such: constructions, partial
   results or analogies in this partition that seem under-used given the current frontier below.
8. **Objects and data on disk.** Codes, certificates, classifications, solvers and engines that a later
   session could reuse, with paths and what they contain.

Be exact about status. Never upgrade a claim: if the source says numerical, write numerical. If two
documents disagree, report both. Give numbers with the precision the source gives.

## The current frontier, so you know what would matter

- **Galois obstruction (Step 19, R7–R8′).** ϑ(C₇) has minimal polynomial y³ + 7y² − 49y + 49 with a second
  positive root 1.2741. No finite vertex-transitive certificate of Θ = ϑ exists. Among odd cycles only
  C₃, C₅, C₉ lack such a conjugate.
- **Asymptotic spectrum.** Θ = min over spectral points (Strassen/Zuiddam). Known points give ≥ ϑ or ≥ 3.5.
- **Galois entropies J, J′** on gadgets (non-vertex-transitive graphs with data in ℚ(cos 2π/7)); a 9-vertex
  gadget G₉ where J fails the product rule; hypothesis (H×) that Lovász duals of products are products.
- **Excess optimal face** of ϑ(C₇ⁿ): dimension 7ⁿ − 5ⁿ − 2n (Stage 26); its rational part needs one
  coordinate in each distance class.
- **Lasserre level 2** limit on C₇ⁿ is open in [3.2721, ϑ].
- **Closed this month:** arithmetic at the prime above 7; rank-type functionals; Fourier-shell inequalities
  on codes (dilution); product-type and conditioning ghosts.

Anything in your partition that touches these — earlier versions of the same ideas, tools that would
help, or results that contradict them — flag it prominently in section 7.

## Return value

When finished, return a short summary: your coverage numbers, the five most important things in your
digest, anything you could not read, and the digest path.

## Resuming after an interruption (added 2026-12-15)

The first set of readers was stopped by a usage limit part-way through. If your digest file already
exists, you are continuing it:
1. Read the existing digest in full first.
2. Work out exactly which files it already covers (its Coverage section, and the stages, cycles and files
   named in its other sections). Do not trust a coverage list that was only planned; check what was
   actually written up.
3. Continue reading from the first file not yet covered, appending to the same digest. Do not delete or
   rewrite earlier content, except to fix an error you find, which you must mark as a correction.
4. At the end, make sure the Coverage section lists every file in your partition as read or not read.
If your digest file does not exist yet, start it from scratch.
