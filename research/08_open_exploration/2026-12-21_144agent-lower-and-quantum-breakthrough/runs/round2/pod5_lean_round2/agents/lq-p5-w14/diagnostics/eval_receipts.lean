-- NON-PROOF DIAGNOSTICS; not part of the kernel-checked proof set.
-- Moved verbatim from the Round-1 primary lq-p5-w14.lean for Round-2
-- strict policy compliance. These commands are diagnostics only and are
-- NOT compiled into the manifest-listed proof module.

#eval p5CheckZ7 1 [[0],[2],[4]]          -- expect: true (0,2,4 are pairwise cyclic distance >= 2)
#eval p5CheckZ7 1 [[0],[1]]              -- expect: false (0 and 1 are adjacent)
#eval p5CheckZ7 2 [[0,0],[2,0],[0,2]]    -- expect: true
#eval p5CheckZ7 2 [[0,0],[2,0],[0,1]]    -- expect: false (second coord differs by 1)
#eval p5CheckZ7 2 [[0,0],[0,0],[2,2]]    -- expect: false (duplicate point)
#eval p5CheckZ7 1 [[7]]                  -- expect: false (entry out of range)
#eval p5CheckZ7 2 [[0]]                  -- expect: false (wrong row length)
#eval p5CheckZ7 0 []                     -- expect: true (empty packing in dimension 0)
