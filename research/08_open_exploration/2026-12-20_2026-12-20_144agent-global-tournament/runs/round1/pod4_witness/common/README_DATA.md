# Pod 4 staged record-code data (Round 1, read-only sources)

All files below are **verbatim copies** of pre-existing repository witness/coordinate
files (or, for `d8_venn_12119.txt`, a verbatim extraction of the `vertices` list of
`research/04_specialized_attacks/stage25_theta_c7/primal/d8_venn_v2x4_12119.json`).
They are staged here only so every Pod-4 worker verifies the same inputs; no source
file was modified.

Coordinates are elements of Z_7^d, one vector per line, whitespace-separated.
An independent set I in C7^{boxtimes d} means: for every two distinct u,v in I there
is at least one coordinate j with (u_j - v_j) mod 7 in {2,3,4,5}.
Equivalently no pair (u,v) has all coordinates in {u_j-1,u_j,u_j+1} mod 7.
