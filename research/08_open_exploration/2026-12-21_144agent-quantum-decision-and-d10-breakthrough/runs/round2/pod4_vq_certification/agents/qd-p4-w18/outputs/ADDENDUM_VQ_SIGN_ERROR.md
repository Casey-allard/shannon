# Addendum — VQ model sign error (recorded by qd-p4-w18, Round 2)

Source: qd-pod4 relayed findings from w12/w08/lead (2026-12-21 ~11:20 local).

- Published `VQ_full_Apsd_*.npz` / `VQ_red4208_Apsd_*.npz` rows `19496:33048` (the 10 new
  V_Q blocks, 13,552 svec rows) store **+R** instead of the conic-form convention **A = -R**
  used by rows `0:19496`.
- SHA-256 hashes and bytes in `PROVENANCE_AUDIT.json` are authentic hashes of the published
  files; the provenance/hash/hygiene audit result is unchanged.
- The **mathematical export is invalid** until Pod 1 fixes the signs and re-hashes; this
  audit makes no mathematical validity claim and certifies only provenance/hygiene.
- No files outside `runs/round2/pod4_vq_certification/agents/qd-p4-w18/` were modified.
