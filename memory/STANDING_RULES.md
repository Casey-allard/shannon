# Standing workflow rules (user-directed, 2026-12-18)

These apply to every session unless the user supersedes them.

1. **Repo-first.** Save every derivation, script, check and result to this repository
   after each substantive step. Do not leave results only in chat.
2. **After each substantive step run**
   - `python3 -B scripts/research_index.py --check`, then
   - commit to `main`, and
   - `git push origin main`.
3. **GitHub `main` is the shared source of truth** for the user and Gemini. Local and
   wick working trees should be synced to it (fast-forward pulls only unless a change
   is deliberate and recorded).
4. **wick is strictly CPU-only.** The GPU is training. Prefix every wick run with
   `CUDA_VISIBLE_DEVICES=""` (and use `python -B` where practical). Do not run CUDA
   jobs on wick during this period.
5. **Preserve provenance.** A substantive claim gets its definitions, inputs, run
   command, numerical/exact output, and status in the campaign README; state changes go
   to `memory/WORKING_STATE.md` or the current handoff, not to a diary.

This file was requested verbally by the user on 2026-12-18.  The previous technical
state and pointers remain in `WORKING_STATE.md`.
