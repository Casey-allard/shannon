# Pod 5 roster (24 members: 1 lead + 23 workers)

Timeline: `c5f2cc0dd3e255de` | tasks: `pod5-lean` | shared task: `task-5`

| Member | Dir | Role | Assignment |
|---|---|---|---|
| `p5-lead` | `workers/p5-lead` | lead | staging build, aggregate orchestration, inventory aggregation, lead smoke module LeadAggregate.lean |
| `p5-w01` | `workers/p5-w01` | worker | inventory core definitions (Defs, Fekete, CycleC7, Decimal) + DefsSmoke.lean |
| `p5-w02` | `workers/p5-w02` | worker | inventory upper atlas (Lovasz, LovaszC7, CubicBounds, Haemers, NonPerronBarrier) + UpperArithmetic.lean |
| `p5-w03` | `workers/p5-w03` | worker | inventory structural bounds (StructuralBounds, ComplementDuality, AsymptoticSpectrumProbe) + StructuralScratch.lean |
| `p5-w04` | `workers/p5-w04` | worker | inventory finite powers/records + FinitePowerArithmetic.lean |
| `p5-w05` | `workers/p5-w05` | worker | inventory lower-bound hierarchy (20 modules) + LowerHierarchyArithmetic.lean |
| `p5-w06` | `workers/p5-w06` | worker | inventory barrier/rank library + SchurProduct2x2.lean |
| `p5-w07` | `workers/p5-w07` | worker | inventory verifier engines, complement/Cayley, stage records + RecordArithmetic.lean |
| `p5-w08` | `workers/p5-w08` | worker | inventory Main.lean API, Tests, audit tooling + SandwichArithmetic.lean |
| `p5-w09` | `workers/p5-w09` | worker | formalize StrongProductAlgebra.lean (new strong-product iso extras, provenance-aware) |
| `p5-w10` | `workers/p5-w10` | worker | formalize StrongPowPiBasic.lean (zero/one/step isos for strongPowPi) |
| `p5-w11` | `workers/p5-w11` | worker | formalize IndependenceMonotonicity.lean (indepNum and shannonCapacity anti-monotonicity) |
| `p5-w12` | `workers/p5-w12` | worker | formalize SubmultCapacityUpper.lean (submultiplicative functional upper bound reduction) |
| `p5-w13` | `workers/p5-w13` | worker | formalize ComplementDualityAbstract.lean (diagonal independent set + abstract squeeze) |
| `p5-w14` | `workers/p5-w14` | worker | formalize AntiblockingBodyAxioms.lean (Target b uniform radius complement inequality) |
| `p5-w15` | `workers/p5-w15` | worker | formalize PowerLowerBound.lean (indepNum^d lower bound in strong powers) |
| `p5-w16` | `workers/p5-w16` | worker | formalize GateThresholdArithmetic.lean (exact rational gate threshold certificates) |
| `p5-w17` | `workers/p5-w17` | worker | formalize SchurProduct2x2.lean (Hadamard product of 2x2 PSD matrices, Bucket 26 infrastructure) |
| `p5-w18` | `workers/p5-w18` | worker | formalize GibbsKL.lean (finite KL/Gibbs and log inequalities, Target b entropy infrastructure) |
| `p5-w19` | `workers/p5-w19` | worker | formalize OrthonormalRepBound.lean (orthogonal-family linear independence bound) |
| `p5-w20` | `workers/p5-w20` | worker | formalize HaemersFiniteBound.lean (finite fitting-matrix rank bound) |
| `p5-w21` | `workers/p5-w21` | worker | formalize FractionalCliqueCover.lean (weighted clique cover bound + C7 7/2) |
| `p5-w22` | `workers/p5-w22` | worker | formalize OddCycleIndependence.lean (standalone α(C7) ≤ 3 / =3) |
| `p5-w23` | `workers/p5-w23` | worker | formalize GraphComplementBasics.lean (complement involution, clique/indep duality) |

Workers spawned directly by `pod5-lean` via subagent calls: p5-w01..p5-w23 (23).
No worker spawned any further agent. No cross-pod reads before the hard sync.
