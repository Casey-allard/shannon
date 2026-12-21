# PRE-FIX snapshot (superseded +R sign erratum)

These files are the audit artifacts from the Pod1 16:11:21Z export (manifest sha256
bcc79eda22e1542b1604a03ce36fff5f96b557601c5185a11d9de4b21bc33691), where the 10
V_Q block rows were stacked as **+R** in `Apsd` instead of the conic-correct **-R**.

Our independent rebuild at that time matched the +R export exactly (129/129 checks on
assembly dimensions/indices/hashes), but the +R sign enforces `-K_V(x) >= 0` under
`A x + s = b, s in PSD`, which is invalid. Pod1 corrected this at 16:23:35Z
(manifest sha256 ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a).

The current valid audit is in the parent outputs/ (post-fix, 148/148 PASS). This
directory is retained only as provenance for the pre-fix erratum.
