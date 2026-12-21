#!/usr/bin/env python3
"""Phase 25 / w4: P2 Handelman degree orbit counts and algebraic field summary."""
import json,math,pathlib
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_degree_field_summary.json'
# Burnside orbit counts from phase25 inline/phase23 cycle types
orbits={0:1,1:1,2:10,3:73,4:808,5:7639,6:67224}
raw={d:math.comb(48+d,d) for d in range(7)}
cum={d:sum(orbits[k] for k in range(d+1)) for d in range(7)}
# u1 minimal polynomial u^3-2u^2-u+1
u=1/(2*math.cos(math.pi/7));res=u**3-2*u**2-u+1
# discriminant of x^3-2x^2-x+1: a=-2,b=-1,c=1; disc=a^2b^2-4b^3-4a^3c-27c^2+18abc
a,b,c=-2,-1,1; disc=a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c
theta=7/(1+2*u)
out={'P2':{'vars':49,'face_dim':24,'symmetry_group_order':392,
 'orbit_counts_degree':orbits,'raw_monomial_counts':raw,'cumulative_orbit_cols':cum,
 'phase23_Handelman_ranks':{'d3':12,'d4':81},'columns_d3':cum[3],'columns_d4':cum[4],
 'note':'degree5=7639 cols (cum8532), degree6=67224 cols (cum75756); ranks d5/d6 not computed. LP d3/d4 infeasible; level1 SOS quadratic module infeasible (Phase24 w1).'},
 'linear_certificates':{'d3':'LP infeasible, rank12, Farkas bTy=-.165119,max_t=-.200826','d4':'LP infeasible, rank81, Farkas bTy=-.00137178,max_t=-.012844; rational y/1000 on stored float A,b','level1_SOS':'CLARABEL infeasible145.6s; SCS infeasible25.3s; no Gram/dual saved'},
 'algebraic_field':{'u1':u,'minpoly':'u^3 - 2u^2 - u + 1','residual':res,'degree':3,'discriminant':disc,
   'theta':theta,'theta_expr':'7/(1+2u1)','log1_over_u1':math.log(1/u),
   'basis':'{1,u,u^2}; u^3=2u^2+u-1',
   'note':'W entries and polynomial coefficients for target/C lie in cubic field Q(u1); C0* rational approximation; ln(1/u1),ln C0* transcendental enclosed by rational intervals. Exact verification needs field/interval arithmetic.'},
 'margin_structure':{'sampled_min_L':.159996678354,'location':'support23 P2 vertex','coefficients':'L range [-59.691066,65.948726], L_const .959181065',
   'implication':'margin is O(.16)=16% relative to L_const; degree3/4 orbit-sum Handelman & level1 SOS fail due rank/multiplier limitations, not because L negative on samples. Higher-degree or higher-module SOS/multiplier needed.'},
 'strategies':[
   'Handelman d5/d6: columns 7639/67224 ambient; symmetry G2 order392; rank unknown; LP may be large but structured; try sparse column generation/selected multipliers rather than full.' ,
   'higher quadratic module: p_i multipliers of degree2 with SOS degree2/3 (degree4/5 identities) or SOS degree3; G2-equivariant/invariant Gram averaging reduces PSD blocks.',
   'denominator/rational: round any feasible Gram/G coefficients to denominator D; verify identity in Q(u1) interval arithmetic; use exact rational LDL PSD; residual vs margin .16 should allow coarse D.' ,
   'analytic decomposition: try express L via p_x≥0 and Wp=m; e.g. entropy/collision inequalities; no explicit decomposition found; P2 margin large.' ],
 'verification_design':'If Gram/c provided: (i) convert to rationals; (ii) enforce symmetry average; (iii) exact rational LDL on PSD blocks; (iv) compute polynomial identity residual in interval extension of Q(u1) with log enclosures; (v) residual bounds vs p_i(z) ranges on compact P2 (max p_i≤m? sum) to conclude L>=0 rigorously.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2)[:3500]);print('wrote',OUT)
