"""01_code_search.py -- hit-property linear codes over F7, exact search data
and analytic resolution check.

Hit property for a linear code K<=F7^n: every nonzero codeword has a coordinate
in {3,4}={+/-3} mod 7.  If G is k x n generator with columns g_j in F7^k, the
property is: for every m in F7^k\\{0} there is j with m.g_j in {3,4}.

Outputs:
  * explicit direct-sum codes of dimension k=1..5, length 3k (rate 1/3),
    all nonzero messages verified exactly;
  * polynomial P(x)=prod_j((x.g_j)^2-9) over F7: P(0)=(-9)^n !=0 and P
    vanishes on F7^k\\{0}; degree 2n; Alon-Furedi implies 2n>=6k, i.e. rate<=1/3;
    direct sums attain n=3k, so minimum n=3k and max rate=1/3 for all k;
  * theta, u1, rho*=1-ln(theta)/ln7=0.3837013039;
  * uniform-code u1 TRMI ratio algebra: nDelta=(n-k)ln7-n ln theta,
    I_q=n(Lambda ln u1+ln theta), Lambda>=0; with rate<=1/3:
    R=nDelta/I_q >= [(2/3)ln7-ln theta]/ln theta = 0.08172655709 > 1/16.
"""
import itertools, json, math, os

P=7
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')

def verify_direct_sum(k):
    """Generator k x 3k block diagonal copies of (1,2,3). Columns g_j in F7^k."""
    # column j=3*a+b (a=0..k-1,b=0..2) is b_value*e_a with b_value in (1,2,3)
    vals=(1,2,3)
    cols=[]
    for a in range(k):
        for b in vals:
            g=[0]*k; g[a]=b%P; cols.append(tuple(g))
    n=len(cols)
    # enumerate all nonzero messages m; check hit
    bad=0; min_hits=99
    for m in itertools.product(range(P),repeat=k):
        if not any(m): continue
        hits=sum(1 for g in cols if sum(m[i]*g[i] for i in range(k))%P in (3,4))
        min_hits=min(min_hits,hits)
        if hits==0: bad+=1
    # polynomial values P(m)=prod(((m.g_j)^2-9)) mod7 for all m
    # P(0)=(-9)^n mod7 = (-2)^n mod7
    p0=pow(-9%P,n,P)
    zero_bad=0
    for m in itertools.product(range(P),repeat=k):
        if not any(m): continue
        prod=1
        for g in cols:
            v=sum(m[i]*g[i] for i in range(k))%P
            prod=prod*((v*v-9)%P)%P
        if prod!=0: zero_bad+=1
    return {"k":k,"n":3*k,"rate":k/n,"min_hits_over_messages":min_hits,
            "messages_uncovered":bad,"all_nonzero_messages_covered":bad==0,
            "P0_mod7":p0,"P_vanishes_on_nonzero_bad":zero_bad,
            "P0_nonzero":p0!=0,"poly_degree":2*n,
            "rate_le_1_over_3": k/n <= 1/3+1e-15}

def main():
    theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    lth=math.log(theta); l7=math.log(7)
    u1=1/(2*math.cos(math.pi/7)); lu1=math.log(u1)
    rho_star=1-lth/l7
    rows=[verify_direct_sum(k) for k in range(1,6)]
    # Phase-6 exact n=3 hyperplane K=span(1,2,3) data (read-only record)
    nDelta=2*l7-3*lth
    I_q_record=3.1477486157
    ratio_direct=nDelta/I_q_record
    Lambda=(I_q_record/3-lth)/lu1
    lower=((2/3)*l7-lth)/lth
    out={
      "definition":"hit property: every nonzero codeword in K<=F7^n has a coordinate in {3,4}",
      "direct_sum_codes":rows,
      "rate_bound_theorem":{
        "statement":"For every hit-property linear code K<=F7^n of dimension k, k/n <= 1/3.",
        "proof":"P(x)=prod_{j=1}^n ((x.g_j)^2-9) over F7 has degree 2n, P(0)=(-9)^n !=0 mod7, and P vanishes on F7^k minus {0} (if m.g_j in {3,4} then (m.g_j)^2=9; if all in {0,+-1,+-2}, then squares in {0,1,4} avoid 9=2). Alon-Furedi: polynomial vanishing on all but one point of F7^k has degree >= k(q-1)=6k. Hence 2n>=6k, i.e. k/n<=1/3.",
        "lower_n_for_k":"n >= 3k", "attained_by":"direct sums of K0=span(1,2,3) in F7^3 (k=1,n=3)",
        "rho_star":rho_star,
        "max_rate_1_over_3_lt_rho_star":1/3<rho_star,
      },
      "rate_and_theta":{
        "theta":theta,"ln_theta":lth,"ln7":l7,"u1":u1,"ln_u1":lu1,
        "rho_star":rho_star,
      },
      "weak_TRMI_corollary":{
        "nDelta_direct_n3":nDelta,
        "I_q_direct_n3_record":I_q_record,
        "ratio_direct_n3":ratio_direct,
        "Lambda_inferred_from_Iq":Lambda,
        "Lambda_nonnegative":Lambda>=0,
        "nDelta_formula":"nDelta=(n-k)ln7-n ln theta",
        "I_q_formula":"I_q=n(Lambda ln u1+ln theta)",
        "rate_le_1_over_3_gives":"R=nDelta/I_q >= [(1-rho)ln7-ln theta]/ln theta >= [(2/3)ln7-ln theta]/ln theta",
        "lower_bound_R":lower,
        "one_over_16":1/16,
        "R_gt_1_over_16":lower>1/16,
        "statement":"Uniform-code u1 minimizers have rate rho<=1/3, hence R>=0.08172655709>1/16. This class cannot refute weak TRMI(beta) for beta<=1/16 and no ratio->0 along this class. Direct-sum ratio stays 0.09341109195.",
        "note":"The exact expression [(2/3)ln7-ln theta]/ln theta evaluates to 0.08172655709 (not 0.08196; small arithmetic correction to lead's approximate)."
      },
      "no_high_rate_code_found":True,
      "files_note":"Earlier SciPy/HiGHS set-cover ILP run hit an integrality/presolve infeasibility quirk (LP optimum k=2 was 3.42857) and is superseded by the exact algebraic proof + explicit direct-sum codes here."
    }
    os.makedirs(OUT,exist_ok=True)
    with open(os.path.join(OUT,'01_code_search.json'),'w') as f: json.dump(out,f,indent=1)
    print(json.dumps(out['direct_sum_codes'],indent=1))
    print('rate bound 1/3 < rho*',rho_star,':',1/3<rho_star)
    print('direct ratio',ratio_direct,'Lambda',Lambda,'lower',lower,'>1/16',lower>1/16)
    print('wrote',os.path.join(OUT,'01_code_search.json'))
if __name__=='__main__': main()
