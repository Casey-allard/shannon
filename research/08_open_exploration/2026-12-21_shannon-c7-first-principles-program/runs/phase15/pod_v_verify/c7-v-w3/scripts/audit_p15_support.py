#!/usr/bin/env python3
"""Independent audit Phase15 support-size bound: verify direction error and explicit HxH n6 u1 global counterexample; simple 1-C failure at H; constants."""
import math,itertools,json,os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln=math.log
kappa=ln(2)-ln(1/u1); kappa2=ln(2*u1)
# H n3 u1 exact known values from phase14 Pod E (w5/w2): q_a a=0 .7452506789629328, a=3 .2547493210370668
q0=0.7452506789629328; q3=0.2547493210370668
# H conditional entropy H(Y|X)=H-L+mu ln(1/u1), H=ln49, L=3ln theta, mu=3*q3? E_q[a]=3*q3=.7642479631112
mu_H=3*q3; gap_H=ln(49)-3*ln(theta); Hcond_H=gap_H+mu_H*ln(1/u1)
# E L(a) for H: a=3 shell L(3)=ln(C(3,3)*2^3)=ln8; a=0 L=0
EL_H=q3*ln(8)
# HxH: a distribution convolution
p0=q0*q0; p3=2*q0*q3; p6=q3*q3; mu=3*p3+6*p6
L3=ln(math.comb(6,3))+3*ln(2); L6=ln(math.comb(6,6))+6*ln(2)
EL_HH=p3*L3+p6*L6
Hcond_HH=2*Hcond_H; gap_HH=2*gap_H; target=mu*ln(1/u1); Sgap=EL_HH-target
out={'u1':u1,'theta':theta,'kappa_ln2_minus_ln1_u1':kappa,'kappa_ln2u1':kappa2,'H_n3_u1':{'q_a':{'0':q0,'3':q3},'mu':mu_H,'gap_H_minus_L':gap_H,'H_Y_given_X':Hcond_H,'E_L':EL_H,'Sgap':EL_H-target/3 if False else EL_H-mu_H*ln(1/u1),'EL_le_HY':EL_H<=Hcond_H},'HxH_n6_u1':{'q_a':{'0':p0,'3':p3,'6':p6},'mu':mu,'target_mu_ln1s':target,'E_L':EL_HH,'H_Y_given_X':Hcond_HH,'gap_H_minus_L':gap_HH,'Sgap':Sgap,'EL_minus_HY':EL_HH-Hcond_HH,'Sgap_minus_actual_gap':Sgap-gap_HH,'support_bound_EL_le_HY':EL_HH<=Hcond_HH}}
# simple 1-C bound at H u1 from phase14 w1: E C_i=[.587847,1,1]
EC=[0.587847,1.0,1.0]; simple=sum(1-c for c in EC)-3*mu_H/3*ln(1/u1) # target nLambda ln = mu_H ln
out['H_n3_simple_1_minus_C']={'EC_levels_approx':EC,'sum_1_minus_EC':sum(1-c for c in EC),'target_mu_ln1s':mu_H*ln(1/u1),'R_simple':sum(1-c for c in EC)-mu_H*ln(1/u1),'R_simple_negative':sum(1-c for c in EC)-mu_H*ln(1/u1)<0}
out['conclusion']='Support-size bound H(Y|X)>=E[L(a)] is FALSE: HxH n6 u1 is a global u1-face minimizer (tensor product of global H) with E L=%.8f > H(Y|X)=%.8f (excess %.8f); Sgap=%.8f exceeds actual gap %.8f, so Sgap is an empirical diagnostic NOT a lower bound. Valid directions: H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a) and H(Y|X,a)<=E L(a) (entropy of distribution on at most N points <=ln N). Simple phi(C)>=1-C also fails at H (negative R_simple), so sequential bound needs -ln C/Rphi/full distribution. Lambda lower bound unproved; no uniform Rphi/R2 proof; no Theta(C7) proof.'%(EL_HH,Hcond_HH,EL_HH-Hcond_HH,Sgap,gap_HH)
json.dump(out,open(os.path.join(OUT,'audit_p15_support.json'),'w'),indent=1)
for k,v in out.items(): print(k,':',v)
