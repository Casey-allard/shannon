# GALOIS FIELD ↔ C1 CROSS-POLLINATION (2026-12-17)

Prompt: pursue both the C1 response–Dirichlet best bet and the 'irrational space' field idea, and cross-pollinate them.

## Shared cubic field

Let a = 2cos(π/7) (a³−a²−2a+1=0). The LC/C1 threshold is u1=1/a=1/(2cos(π/7)); its minimal polynomial is u³−2u²−u+1=0, with all real conjugates
u1=.5549581321, u2=2.246979604, u3=−.8019377358,
which are exactly the positive/negative reciprocals of the 2cos(2πk/7) eigenvalues of A(C7): the singular points 1+sλ=0 of W_s=I+sA. In particular θ(C7)=7/(1+2u1) is in the same field. Indeed
θ = −1+6a−2a² (integer coordinates in the {1,a,a²} basis),
minimal polynomial θ³+7θ²−49θ+49=0, conjugates 3.3176672074, 1.2741266791, −11.5917938865; trace θ=−7, norm θ=−49, and θ(C7)θ(C7bar)=7.

## What the field does and does not give for C1

- Exact C1 certificate rational function has rational coefficients (deg 54/54 on S21 and 38/38 on S20). Its endpoint u1 is algebraic; at u1, C1 = 0.300422250293... (>0), which is a generic degree-3 field element: in the basis {1,a,a²} it is
  −73608312/49·a² + 165396360/49·a − 59029240/49.
  Its three Galois conjugates are .300422, .735960, and −7,749,652.46. Thus positivity is **not** Galois-invariant; no simple trace/norm sign descent is available from the endpoint value.
- The entire interval [u1,.60] is one real branch; no field automorphism maps it to the other conjugate thresholds while preserving the KKT/probability regime. A 'rational in irrational space' statement is only a coordinate statement: {1,a,a²} coordinates are integers, but scalar rationality is unchanged and degree3 is preserved under any field automorphism.
- Cross-pollination conclusion: the field explains the algebraic position of u1 and θ but provides no new direct inequality for C1. The concrete positive link is the cubic parametrization s↦x=1+2s, θ=7/x at s=u1; any future proof using the field must be a K-valued (or conjugate-symmetric) certificate, not a basis change.

## Suggested next computational test (only if pursuing both)

1. Factor the C1 numerator over K=Q(a). If new factors of degree 1/2 appear, read out a K-rational SOS decomposition; if it remains irreducible (current degree-52 squarefree factor), the field adds nothing to the n=2 branch.
2. Define a K-valued moment relaxation for the n=2 KKT equations (replace real arithmetic by K with all three embeddings), solve it, and check whether all embeddings are valid semidefinite descriptions. If the negative Galois conjugate kills feasibility, this closes the Galois extension rather than proving C1.
3. Keep C1 as the main line; use the field only as a parameterization/check, not as evidence.
