# Round 3 — adversarial and prior-art check (first check round)

This is the first round in which prior art and adversarial review are allowed.  It is
still not a kill round: every objection must come with an exact statement or
counterexample and a repair attempt.  The generator seats do not rewrite their notes
here; the examiner and librarian write independent reports.

## Inputs

- `../round2/RESULTS.md` — the unverified Round-2 ledger and the open U dispute.
- `../round2/lead-U.md`, `lead-P.md`, `lead-X.md`, `calculator.md`, and the sceptic notes.
- `../round0/` and `../round1/` for definitions.

## Independent examiner questions

1. **The U dispute.**  `lead-U.md` says `U({(0,2)})=1/4` (a one-word n=2 code with
   nonadjacent coordinate values) and `U(C10)=1` via a nonuniform clique-edge umbrella;
   `sceptic-U.md` claims `U(C)=1` for every nonempty code by translating C to contain
   `0^n` and using `q_{edge}=(1,0,0,0,0,0,1)`.  Decide which is correct by direct
   calculation; examine whether coordinate-wise translation preserves `W7`-optimization
   in the sense needed.  Verify `U(C10)=1`, the uniform value `10/theta^2`, and the
   claimed membership/weights of the explicit umbrella.  If the sceptic is wrong, give
   the precise failing line; if the lead is wrong, give the counterexample.
2. **A-I3 refutation.**  Check that `{(0,0),(2,2)}` is a code and `P=(1+t^2)/2` has
   roots ±i.  Check the explicit 33-code is a code and its proximity polynomial and
   cubic discriminant.  Check the n=2 threshold statement `P real-rooted iff
   P'(1)^2 >= 4/|C|` on at least a random/boundary sample.
3. **Proximity–Fourier transform.**  Verify the displayed identity and coefficient
   normalizations on the explicit examples; flag any missing normalization.
4. **Census claims.**  Re-run/verify the 980 maximum 10-code count, `q=(16,16)` for all
   980, and the 33-code `q=(73,70,81)` if the scripts/data are accessible.  State
   exactly which independent check you ran.
5. **Umbrella geometry.**  Check the uniform total-weight claim and the convexity/SDP
   membership claims for obvious errors; no need to reprove everything.

For each claim: accepted / needs correction / refuted / not checked, with numbers and
the exact reason.  For any kill, give the best repair or modified statement.

Write `examiner.md` in this directory and return ≤250 words.

## Librarian questions (exact prior art, not a veto)

Use the repository archive index and records.  For each cluster, find the nearest prior
statement, with file path + line range and the **precise difference** from the Round-2
result:

- the umbrella weight body `W7` / `U(C)` / uniform-vector extremality / nonuniform
  umbrella premium / localization;
- proximity polynomial `P_C(t)`, its Fourier transform, real-rootedness/Hankel
  conditions, separation density `p_i <= 2/3`;
- critical-edge census `q=(16,16)`, the 980 maximum n=2 10-codes and their orbits, the
  33-code and `q=(73,70,81)`;
- A-I1 (every coordinate has a pair escaping only there), B4/X_n slicing identities.

For each: exact prior statement, location, and whether ours is identical, a special case,
a different normalization, or not found.  No “already known so kill” verdicts.  Write
`librarian.md` in this directory and return ≤250 words.

Local archive helper (from the pan-math campaign dir):
`python3 -B tools/archive_local.py "<query>" --limit 8` inside
`research/08_open_exploration/2026-12-18_pan-math-synthesis/`; or the full
`memory/ARCHIVE_INDEX.sqlite` if needed.  Do not use the web.
