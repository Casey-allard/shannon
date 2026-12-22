"""Pinned Phase85 n15 D563 baseline K15 (rank5, pivots [0,1,2,5,9], order identity).

Source: Phase67 w1 (ordered record) canonical RREF, reproduced in the Phase85 brief.
Float R_phi .6874849560509868; exact Decimal R_phi starts
.687484956050986319391373981148873460695794098531819743712886993026...
"""

K15 = [
 [1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],
 [0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],
 [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],
 [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],
 [0,0,0,0,0,0,0,0,0,1,0,0,5,0,3],
]

# Exact reference (Decimal, 80 digits; w5 phase67 decimal_60/80 agreement).
EXACT_BASELINE_RPHI = (
    "0.687484956050986319391373981148873460695794098531819743712886993026"
)
BASELINE_FLOAT_RPHI = 0.6874849560509868
# float reference values (brief)
BASELINE_R2 = 0.42503544806341464
BASELINE_RJ = 0.30796384157479
BASELINE_RFULL = -0.2749749750577495
BASELINE_D = 563
