# p1f-w2 value table (computed by script.py, gate mirror v5)

| graph | n | theta exact | theta SDP | chi_bar_f exact | alpha |
|---|---:|---|---:|---:|---:|
| Kbar_2 | 2 | 2 | 1.9999999983 | 2 | 2 |
| Kbar_3 | 3 | 3 | 2.9999999983 | 3 | 3 |
| Kbar_4 | 4 | 4 | 3.9999999986 | 4 | 4 |
| P3 | 3 | 2 | 1.9999999978 | 2 | 2 |
| C4 | 4 | 2 | 1.9999999998 | 2 | 2 |
| P6 | 6 | 3 | 3.0000000134 | 3 | 3 |
| C5 | 5 | 2.23606797749979 | 2.2360679793 | 5/2 | 2 |
| C7 | 7 | 3.3176672073941 | 3.3176672104 | 7/2 | 3 |
| Cbar7 | 7 | 2.10991626417474 | 2.1099162676 | 7/3 | 2 |
| C9 | 9 | 4.36008958143406 | 4.3600895675 | 9/2 | 4 |
| Pet | 10 | SDP only | 4.0000000107 | 5 | 4 |
| C5_sq | 25 | 5 | 5.0000000018 | 25/4 | 5 |
| C7_sq | 49 | 11.0069156990181 | 11.0069157247 | 49/4 | 10 |
| C7_x_Cbar7 | 49 | 7 | 7.0000000416 | 49/6 | 7 |

Exact identities: theta(C7)*theta(Cbar7)=7; theta(C5)=sqrt(5); theta(C5^2)=5=theta(C5)^2;
theta(C7^2)=theta(C7)^2; theta(C7 x Cbar7)=7; chi_bar_f(C5^2)=25/4; chi_bar_f(C7^2)=49/4; chi_bar_f(C7 x Cbar7)=49/6.

Schrijver theta' (entrywise-nonnegative Lovasz SDP): gap vs theta <= 1.5e-8 on all poset graphs.
H_f^F (from map): C5=5/2, C7=7/2, C9=9/2, Cbar7>=7/3, P6=3 (perfect).
alpha is NOT a spectral point: alpha(C5^2)=5>alpha(C5)^2=4.

Strict co-homomorphism relations (G<=H iff hom(Gbar->Hbar)): Kbar_2<=Kbar_3, Kbar_2<=Kbar_4, Kbar_2<=P6, Kbar_2<=C5, Kbar_2<=C7, Kbar_2<=Cbar7, Kbar_2<=C9, Kbar_2<=Pet, Kbar_3<=Kbar_4, Kbar_3<=P6, Kbar_3<=C7, Kbar_3<=C9, Kbar_3<=Pet, Kbar_4<=C9, Kbar_4<=Pet, P6<=C7, P6<=C9, P6<=Pet, C5<=Kbar_3, C5<=Kbar_4, C5<=P6, C5<=C7, C5<=C9, C5<=Pet, C7<=C9, C7<=Pet, Cbar7<=Kbar_3, Cbar7<=Kbar_4, Cbar7<=P6, Cbar7<=C5, Cbar7<=C7, Cbar7<=C9, Cbar7<=Pet

Monotonicity violations: theta=[], chi_bar_f=[], alpha=[].

All theta SDP values agree with closed forms within max abs diff 1.24e-07.
