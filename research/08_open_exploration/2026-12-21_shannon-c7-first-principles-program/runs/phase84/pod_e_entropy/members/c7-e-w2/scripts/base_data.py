"""Pinned Phase69 n18 D2069 baseline K18 (rank6, pivot [0,1,2,3,5,9])."""
K18 = [
 [1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
 [0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],
 [0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
 [0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],
 [0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0],
]
# Brief prints a Decimal70 value ending ...530270, but brief also quotes w3 Decimal80 ending
# ...5301803406474230; our independent Decimal80 confirms the latter (the Decimal70 line in the
# brief has a late-digit typo at digit 67). Use w3 Decimal80 as the exact pinned reference.
EXACT_BASELINE_RPHI = "0.8201487036600281658577678895733808781464077347795470474464486095301803406474230"
