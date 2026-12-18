# External record check — row-dependent substitutions (2026-12-16)

Source: https://zenodo.org/records/25299873 (DOI 10.5281/zenodo.25299873).
Repository snapshot: nazeeh111/open-mathematics commit a6ab401322e073913763bd6a2b3d62a3e61617ad, path problems/40-shannon-capacity-c7.
Downloaded 2026-12-17 to /tmp/c7-record (not copied into the repository).

Hashes of the two key files:
- data/verified.json sha256 c43fc49ac61b70f42d794c4870036306358ea3c641d64a39c7194777f310a81c
- data/code.json.gz sha256 71f7e0206eef864b292cf7be323b9e26a6bdc5130ea259bf6c670043892fa077

Commands and observed exit codes:
- python3 -B verify.py -> exit 0, 9.5 s; printed M = 139381944687785834540912851152864644738977536423428972831229760236434648480675807511820607443843232929525011026461171897379035377391156373708237070147804103725624931342461756759763941832434960135470234681527180864209086762134689046394589427894911185911294355324023259314947278280163819750574438560068705330991904052565353311880282334033327482580352994101313217 and lower 3.258840854198368095938177042064.
- python3 -B check.py -> exit 0, PASS 3.258840854198368095938177042064 full implicit separation, cross powers, orientation and 118 sampled messages.
- python3 -B bounds.py -> exit 0; exact 700th root interval [3.258840854198368095938177042064889497, 3.258840854198368095938177042064889498].

Scope: this independently replays an external certificate; it is not a theorem created by this lab. The package README says the final target was not rebuilt in Lean; the exact Python verifiers above are independent of the search. Note this external lower bound is 9.9452259761e-8 above the prompt baseline 3.2588407547461085; the corridor upper bound is unchanged. Whether to promote it to the working corridor is a lead decision requiring the external proof to be accepted.
