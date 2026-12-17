# BELL TONES → 2-OF-6 → THE ATTACHED GEOMETRY

Source: the live SpiralCore app, https://spiralcore.netlify.app/ → **Bell MF Codec** tab (also parsed from its built-in data: `BELL_MF_FREQUENCIES`, `BELL_MF_PROFILE_DATA`, `bellAxis2PreservedPair`). The app explicitly separates published telecom facts from its derived geometry layer.

## Published Bell layer (what 'exact hertz' means here)

- Six nominal frequencies: 700, 900, 1100, 1300, 1500, 1700 Hz = 100·(7,9,11,13,15,17), arithmetic step 200 Hz.
- Exactly **two frequencies per signal**. There are C(6,2)=15 two-tone signals.
- ITU-T System R1 (Q.320): the ten digits are exactly the C(5,2)=10 pairs among the first five tones (700–1500); the five pairs containing the 1700 Hz tone are KP, ST and three spares. Q.322 sender tolerance ±1.5% (at 700 ±10.5 Hz, at 1700 ±25.5 Hz); KP 100±10 ms, other tones/gaps 68±7 ms.
- System No. 5 (Q.151/Q.153): same six-tone set, alternative labels; ±6 Hz tolerance; KP1/KP2 100±10 ms; other 55±5 ms.
- App's receiver allowance after Hann–Goertzel estimation: 0.05 Hz (receiver-only; not a sender tolerance). So the nominal frequencies are exact integers but the physical system has large, stated tolerances; the exact-Hz values are labels, rescaling all six leaves the code unchanged.

## Derived SpiralCore layer

The app states: each AXIS2 half-turn preserves exactly two of the six unoriented five-fold AXIS lines, exhausting C(6,2). The same pair indexes the two-tone chord and the Cl(0,6) bivector B_ij. The fifteen AXIS2 lines correspond to 15 bivectors. Each of six H2 decagons is perpendicular to one generator and its ten oriented roots collapse antipodally to the five AXIS2 lines containing that generator; hence six 5-cliques, 30 (generator, pair) incidences = 2·15.

**The arithmetic object is the Johnson graph J(6,2)** (a.k.a. triangular graph T(6)=line graph K6): 15 vertices=2-subsets of six; two adjacent if they share one tone. Spectrum from adjacency: degree 8, eigenvalues 8 (×1), 2 (×5), −2 (×9). α=3 (a perfect matching: 3 disjoint pairs); Hoffman bound = 15·2/(8+2)=3; for this edge-transitive graph θ=3=α, so Θ(J(6,2))=3. **No C7-like theta gap lives in the 2-of-6 graph.**

## Comparison with the four attached graphics

| graphic | Bell correspondence | verdict |
|---|---|---|
| cube along diagonal → six outer + centre (W7 after 000~111) | the six outer vertices can be labelled by the six frequencies; C(6,2)=15 pairs | count matches, graph does not: W7 ≠ C7; the Bell pairing is K6-edge (2-subset) data, not the 7-cycle |
| six neighbours on three axes / octahedral six | six ±e_i are six *unoriented axis lines*; all 15 pairs again | 12 octahedron edges + 3 antipodal pairs = 15. But SpiralCore's six are five-fold axes of H3, not orthogonal ±e_i; same C(6,2) combinatorics, different geometry |
| seven words 0,±e1,±e2,±e3 | outer six are the six lines; all 15 pairs as Bell | the displayed confusability graph is K7−3K2: it colors 3 antipodal pairs 'distinguishable'. Bell uses **all 15 pairs** as valid signals; that 12/3 split is not the Bell codebook. α=2, not a code |
| ten disjoint squares | 10 = C(5,2) = the ten R1 digit pairs among the first five tones | numerical coincidence only unless a map is supplied; α(C7²)=10 is independent |
| three squares slide (GIF) | no Bell counterpart | Bell has nominal 68/55 ms gates and 100 ms KP, not a slide; the GIF is a rigid torus glide |

## Bottom line

Your 2-of-6 link is real at the combinatorial level: six axes/frequencies, C(6,2)=15 pairs, and SpiralCore's AXIS2/Cl(0,6)/Bell table share that pairing. It is a **Johnson-graph / bivector incidence structure**, not the C7 graph: J(6,2) has θ=3=α (exact equality), while C7 has α=3<θ≈3.3177. The exact hertz values are arithmetic labels (100·odd integers) with stated tolerances; they do not enter the geometry or a capacity inequality. A C7 attack would need a new map/inequality from this incidence structure to C7^n, not just the expected C(6,2) count.

