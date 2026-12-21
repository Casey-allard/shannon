-- non-proof diagnostics; not part of the kernel-checked proof set
-- These two #eval commands were moved verbatim from the Round-1 primary
-- `lq-p5-w12.lean` (lines 719-720).  They are evaluation receipts only and are
-- NOT listed in `lean_manifest.json`.  To run them, place them after the
-- definitions in `lq-p5-w12.lean` (or append them to a copy of it); the
-- kernel-checked example results are the theorems
-- `Pod5.p5EvenRatPacking_pass_example` and
-- `Pod5.p5EvenRatPacking_fail_example`.
#eval p5EvenRatPackingB 2 2 p5PassExample
#eval p5EvenRatPackingB 2 2 p5FailExample
