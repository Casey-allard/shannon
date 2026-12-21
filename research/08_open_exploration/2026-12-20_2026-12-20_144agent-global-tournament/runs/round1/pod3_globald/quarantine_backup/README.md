# Quarantined root-spawned backup worker artifacts

Root intervention at ~18:16–18:17 EST spawned a second set of top-level
`p3-w01..p3-w23` workers while the first (pod3-globald/p3-w01..p3-w23) set was
already running. The root then resolved: the 23 descendants of `pod3-globald`
are the official Pod 3 workers (artifacts under `workers_lead/` and
`candidates_lead/`); the root-spawned backup set is stood down and quarantined.

This directory holds backup/pre-redirect leftovers (`p3_wNN/` from backup
workers, plus partial legacy `workers/` and empty `candidates/` dirs). Their
`submission.json` files were renamed `submission.json.quarantined` and their
worker-dir manifest copies renamed `manifest_worker_copy.json`, so the shared
`checks/collect_artifacts.py` counts exactly the 24 official Pod 3 members.
Nothing here counts toward the official 24 roster or gate results.
