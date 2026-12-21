# RETRACTED provisional d10 "M=135002" cavity extension

Status: INVALID / REJECTED — NOT A WITNESS. Do not count or audit it as a record.

The provisional witness `witness_d10_M135002_cavity_ext_REJECTED.json` was built by
`../extend_134753.py` (now moved here) from `../../qd-p3-w02/witness_d10_M134753_canonicalPS.json`
by adding 249 points in first-layer coset 262 that an erroneous bitmask computation marked
"addable".  The pinned verifier v1.1.0 rejected it (`verify_d10_M135002.json`):
conflict pair [44744, 134938] found by both independent methods.

Root cause: `forbidden[W-1] &= mask_last` applied to the 2-D array forbidden shape
(16807, 263) indexes ROW 262 (a coset), not the last 64-bit word column.  The correct
mask is `forbidden[:, W-1] &= mask_last`.  With the fix the forbidden row of coset 262 has
all 16807 bits set and the canonical-PS witness M=134753 is maximal: 0 single-point
addable points (same as the M=134705 seed).  No M>134753 witness is claimed from this pod.
