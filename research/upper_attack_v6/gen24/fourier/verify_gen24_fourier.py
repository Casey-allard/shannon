#!/usr/bin/env python3
"""
Standalone Gen 24 Phase A Verification Script — Track Fourier
=============================================================
Verifies every numerical claim and theorem in gen24_fourier_report.md:
  Part 1 (Thm G77(a)): Zero-solver-trust 1,977,326,743-coset strict contraction
      of (15, 4) H_{15,4}^{hub_glue} (R = 4/15 = 0.2667 > 0.25) via embedded
      647-orbit cross-block dual witness, exact eta-shift certificate, and
      rank-2 cross-block SVD entanglement anatomy.
  Part 2 (Thm G77(b)-(c)): Exhaustive cyclic (14, 4) (0/5 AF) & (15, 4) (2/3 AF,
      min_wt = 6) classification over F_7, exact DP zero-coset count
      3,230,766 / 1,977,326,743, pure-zero 16,807/16,807 surjection obstruction,
      and zero-solver-trust 1,977,326,743-coset strict interior contraction
      (eta = 0 identically!) of cyclic (15, 4) H_cyc (and its reciprocal).
  Part 3 (Thm G78(a)-(b)): Shifted Collective Dual B_shift^(beta)(U) & 1-Cut
      Hyperplane Edge-Exclusion Law on HeavyEdge (10,4), (12,5), (13,5) codes,
      plus Exact Edge-Span Factorization & +-1-Column Anisotropic Collapse on
      Wild2's adversarial non-expander U_rep = Delta_3(C_7^3) + U_EF(9,1).
  Part 4 (Thm G78(c)): Exact 4-triple equalized kernel phi3_eq (constant
      -0.094412713344 on all 8 edge pairs), exact 1-line Zero-Truncated
      Bernoulli non-factorized global n-D kernel Psi_3^(d) (zero sign-flip for
      all union weights >= n - d), sharp Gate G1 (C_5) impossibility (+0.309017),
      and G1 diagnostic on unconstrained ambient subspace-tailored triples.

Hygiene: 100% standalone, zero cross-track/oracle/redteam imports, 1T, <= 2 GiB,
         -B -u -W error, exit 0, zero warnings.
"""

import base64
import gc
import itertools
import time
import zlib
import numpy as np
from scipy.optimize import linprog

C1 = float(np.cos(2.0 * np.pi / 7.0))
C2 = float(np.cos(4.0 * np.pi / 7.0))
C3 = float(np.cos(6.0 * np.pi / 7.0))
ALPHA1 = -1.0 / (2.0 * C3)
TH7 = 7.0 * (-C3) / (1.0 - C3)
COS7 = np.array([np.cos(2.0 * np.pi * x / 7.0) for x in range(7)], dtype=np.float64)
COS5 = np.array([np.cos(2.0 * np.pi * x / 5.0) for x in range(5)], dtype=np.float64)
W7 = np.exp(-2j * np.pi * np.arange(7) / 7.0)
ZETA7 = np.exp(2j * np.pi * np.arange(7) / 7.0)
F7 = np.array([1.0 + 2.0 * ALPHA1 * COS7[x] for x in range(7)], dtype=np.float64)
F7[3] = 0.0
F7[4] = 0.0

# Exact float64 compressed 647-orbit cross-block dual witness for H_{15,4}^{hub_glue}
HUB_B85 = (
    'c-j@1cRbZ?7{;GodXtouA|pg7p^T8uLq^ES%3kN#dy|nmR!NkMlI)DA%qW!Gt07TT_DWJlOG8G~`}EiOoO6EXd4A7*U*GG#ey4h5'
    'bjRJvI*d@XN6ly{9$(EA<w&f@!rhP6#_UR<^yZkF=k8h<Y?k#Gz(w%Tm}}OBGY|3$P<Q9XVq8%@eCa()9cIIFnr`RP;I8(!`aJV`'
    'yx&iB*WG^;VeYM7`A5Y<Y=8cr4DM&8ICi_lPwi`E*v7J{Tq!RdS1n^t-#_`d*NR8Hao=Seb#98&yFCWbp#3(#`2;{J{oV83rvMdm'
    'NZsxZgbO@jEdToDWB-M=4Y!XKVf4?BQ;Ev1@M}-!;1#ZG7;Tm}K`A!S6BH%8qc|AHj#)WtF!C_trpdLB`SE}rOY=S$4gi1CsOrM('
    'Vmw|`da#}~4iMLa2;n{cfc{(kMn8EHie{dsS-cIxC?RyiWo}mxahvcdK3|OYG*7RTZi&TfK5mnrVmXH&`N_N)aZSLeob&9ej4P~m'
    'zYR8svV&J@<Fz}&v|xRd!)I^AhY{1zLGd%m_|i%vv)f_{cIY)4yLsClS{y=DE|jHU%Z3j$!Onw#7`?}t7xw~E_)<Q#n2685(tql%'
    '=mG`StoN-PoI#K`{Iz3nDn|AV-4a$#;4yP*PS0c?<XJII$8NI&v{IS*LfaNko?YdkU9blAJY3%Ikc!pYWxn5-NW)6vroXgA9Rd08'
    '(ERFt2+)=%+g}}}k$o4fcM9-<LNLn-sfsJOrH6CLcyBgFw3~`D!Fs@u&NhAMcm<;>zBdKTs$jO>``o6kV>oCg{yZc&fNNOWg=8^*'
    'VAr_X@wwI<zDmhG5kBbv3@14i592sEk&{q#lNJHn=O6je90LHUMjFlh34*T+ZGtPOZ2>Jsa2#=<W5x*2R2Ii+h&S!8F;VdcKFh(f'
    'hI>Y^nPc0o+Po-;S>Gh0{LB*WU;k9ew&V<hI*vawB8>o5^)M|SHo;4N_czEMB<K4q;8Uy~1f8sUmnQ9qp4JW)RVR>rIW63?)Iy+8'
    'vhZ_?#2G-7ENhj{M*zAxQaL~E1VNsMRM+jG1G3e3xP8tI&LrQjr)QX9$D}J#n>*s*s#2Jrj1bXLnCu3zRUbeNcVxbBh5`~(opG7+'
    '093zW9}E3BIM}n&8dx*|sb8=c^U{S;?Y1LhZ9dR;eOSoe(;1Kww6>)<LiVl`$|W5{-?0$`9K}I^403jk=-5DG8;A!)IsnpjJU02<'
    '6jr}SHcE^dV~E#&KKeEi(235`jwdF7#F^F#3xxo(k6hK<N&{}Ag*T&qj$jnrVX4)G0JVgwvr@#MJooJunol4ojePnl#%T#Auj=?V'
    '<hTP;ZakInj+{3W@rO=P;p?E8-A3KRfbMy2*<VTecaC~k`?emwmMaz*U+W4e`{4zy7Ehv=fommt{5UlL=-c{dC{E6BqdQv+Bj$pU'
    'Thcb5Ni8XAPcp)-nbLmQz8CQXewn%a<tol=`IG3?;SY>-PcsXi9PA;{aw@>ujhs6qwOIZ*E_;!z)^`6Q9#P-YoHFDC7vI{Pyyil5'
    '$Re<^u{{_IIDY#IZEnC2{i%^OosEMYs_d2ZD!}Mz&_e$P4`3HU@ynt47%hISsiV0<*|I@hUAsTgG2>Q1z7MR}$0ybF6k`5sU)3WH'
    'C<D6N<R6}H2hW}FWZB9V;=FhJ{=H4p!yBC*DGgGIj*4ofT2c(Kx|zk+bgBj3$U2+1UD5(KF8@$g(()p{IoPCA{;PS_Ys>pfm)v1+'
    'bNZleVjh0-;rtt4Zo-wMq0yhuM=`R@-Ia>zP~s%`l_sqZ{@&(_YxoLqMZ_%IX+9~SWqWMgvDX!sHD+xdp}6Ds#`A_k$*S;aV%^$S'
    'x+m6p8TVUUDFi#(Iv9Jmr{IX18!B~auF!S<lF)=19iLevf41naFWhW?GhT0xr?xu0*(5^;M?JB%VyTvZW}`#{Kl@`wzumdMFdsY~'
    'd@ty*YZ`9p?06y3kb*Jw=+(=4bWnY;D7Z_C0ulwRf**>aG2(qo9r0ENx!_oiO@Ew$S|A=1S}aBS{CxUYnHPTHofsgIuo)Qc$+zzD'
    '1!7d=xY|4sgYTJiY1rM0#d-qttw_ZYD^ObE_3%E7ex+8UTsl_d6SnNLa>VaenOde@2>+6rktGq)SiZ6)d{~SZBem2d^BOzQ7!RA^'
    'iJ$=T?QJ?w^#gP`CwOoq5dI17lD{ECxKG;g`<s;wAlFYye+Hc(bhc(Ds)Ky)y4{y!C=$X7-c4(3g~I&V$jLG?KhU>BI!S&+Z@J8j'
    '|H24|<9TcAw>p7)f?~NYRhw{S!179ztcNs}!`P0&u<fUd2UbY`6aq`HzqbdMs{Fju4^(l3*?aqvQo<)&<9d-&FF>@@s}))Dfad1o'
    '>VN8jQkK?irU>zyW*K(TKC+*r^XJN%BhW#cx}le4O0IvK`>&J{OzU^PUNdimyGPTSSVPIaDd`Mql?x<~ceWk$JciNiU6+H&-hj+;'
    'Y^hNogqq3ykg6lxe(s_VX&wjvB!PL|OTn=Fy9jfWG2yaCQX@BtydL9T;+H2}w>){jxzGT3u0P@LnJ4SdT`0O_O?-+rHdFaR7i5e@'
    'P2J>diLZw|>6o>HdgFCh)1O=6j~|7)f(?j&eH1C~S0r;~{M;@MUs4}*bMvQ09l(uDD+7JR_rmmkp1$P-$YfK&#7-}$sQ2W^lr|>&'
    'UbQl3-38^e6DJ$bnS*HR(48`B8qSUj80xTf!04oiCE#E{d|qs=w?iQClG09veXbZCt<rt;m=4R24XJhiUc_#^FZ*_dUce}gqVIm5'
    'TwgEY`+J$(fAK@!Ums&|MXT+WVk+@XO5Mg7HKGrJF`yi@hH#m>re5D*jD*<*AGufn?AM9;-4KD5PV1SqFQ3NfS=;gOi?JAG+SKhy'
    ')g>IOO*_>pfa0VorNr8o_^yhbK%@ql3)R<SxqYB{Xz&})fjDv<hoJYjZCKwrH87{k6<pW8dU$8QJyt!)DKa^{ACmXks!TBCF`BcB'
    '*BaKs2U*ruWrdSEGCCW@hov#vF*3FDE)B=&C%sm9vLDL_N$G65k8yh6YKlgr0Y;6X+xgzx<K<q*8yub{aJD|-gP6i$jQq#Ut0Ip8'
    'm5rrD=!`0vPo6QuteS+Av`@X$)}(HirR5SFF~>tW_doom5Mo|xmp(;u1Y5@Pu`Y9*ct=lqSQUd#(?ZGR5Hpe!9-Hd_Fvc456DwhN'
    '$@#0~Pu`qUhvuGr6&V6nBo9g75Pj_r7oRQgIbJ1om0%unJaQZ~P9FAdmt;Vqk4XXJ4#`Uf2d0175PfHk`P2xL*LzwztqZo`B3|}G'
    'KZ<Z6*PPjqzaNlr%RuW7J75x;d7Z1TgHg)++0|GJIIyo?-2Cbo#eglu?8$GUS7x?F<q_h$Y*YESeaL-q1ZTHCJp_kt^(Vffkp6Gy'
    'n&~)AxJn()FnUgh%$`39KJ4Uoj1QEOm&TyltK_0DsE*4AI0t-@A8dU7BD)ijIk|kTH*QNDwATDFYh{mtLb)rkh8ARQ9*Nj~ewmzu'
    'Ia@<-KjBJC<lE6<M{rwzCpTgz@y(l*ZRzgh{GF2`LU|?-=x$n);cS7?z^G2DqBk@Qn2%N`n&PBY+PjYugwvj!^*5HtdUL&=i7G0D'
    '!>--J&yIob{!mAYw^3xB3)@`z$oKi`N~qrz&UBq>nHeWsj+gw5`lJtcmxs-ki`1cx(Rh|B9E`(<lI5lElY9_oJ!eWe2Iyx-&Dtb7'
    'K6>qw*!2cqSmoAl@O7bsMz;v%=HA_;AEu17@Ai0wx5BSyI2>|Mh4K#_Ao>yDIj8=^ACDJ?R+yb6yu^gN3T<=3NH?!sz{efq_(n=p'
    'y9b^trglDms10T}vVK+<>JZ+0#;!4OW2b)<^DZrVz<jT`{NM+Y17fPrJuvsfTXN-{)*H@K(CswytM6zKzrvo;91{cYyxD7+B#uM('
    '17q>v2$GX}E;SX)o&dxSTsx=9`Gxzl%4?;u+w~mYGbc%1c)Mz1Gzr)4n{OIf_`stx9;ef$oiW;!X0k`d892DY1L9{~u_XP<o_8U_'
    'g!h;nXI`R%l=7%JX*H5#jtE8fnZfeF>`Fs@GN9+Peex>g`(4IV>!~1MIa62?Z%_PM-NW9IhXNzd8Y3udj=--W%VdlL$b2^6{PuP-'
    't_<s_&3qUQs|@!%^Q=ga@V%wx?nLHb=k@f3s%YR@ZB@Vc%NO>H*Sy}U>jFq#@s?0(7`~nONa0VPFEIK_`J>yTFtTlyDCs+eY0mac'
    '&%eatLf5C%OOsk~^tw`q^D5DmzbJnbJpmjByA_`DJ3*qsEWMBE1hicEHQG5BjpJ=-?#~R3FlxS%E-M)boNwl=lY>v=miDyuLo)%u'
    'q@wXTev3QQP*RdBE{Bu66E!9|-~mbsJ5<;!g5j-asPG~O@nO%-SWW#v+@VyRXP-lK)@$-UT_p^o*P?g%<D;>PZph%u(QsT?TcrIb'
    '^)OzzQDEV*oy@xt#nnZ^+eBHwH{0#HFr^Z)G0lhc{h5MM*>(nQQ?R56#1Q{Uzfek{yF*M|SJxw5!l!d$-SlO`@9B$?HraHDIxrz;'
    '@=b~OiKo2QV^S|+u5G%3R0w|#OnXF#4}7~*Kf~_~EOTl9EHbn){rEcz=@6oGd#C#^naNzSR2_UQuM22#Q)*=f9medq3@IrjuPZza'
    'DEm!xq-Ch6DCq^K#@#nGPFoYdXpYVLr4RdRsCL$!d+}KpS8m(C`_i;kPGJdn!K|Q#63F|`xqznsEQmivubZtm1DhsUCuuc%jFhSC'
    '7p5Iy!ZfY^OQ;#XoWEh<$~LlY%lIFSDSM)`z$N=7G6#8gwa83sLExYAhv}`y0kMQjo|+^2N+`9nGqeUP4LzMoDtVq0wz2e3Is}q('
    'q5~3vM$k>$ICn}o0LR;zhJ3R!CwzsxIlhPdE}wJiWUvYd9+(Xj2v^1E*aIV#32i(Xw9Y%$*%eO=-Wg@I6P-Rw6%3s8A%0DziX@q0'
    'WHjB?{&YWn>-ReIrws9*A09ua?o%;J>VC}4WCrp#iZ+~YCAo}|ZrA*b7km$Sm$<I#!(O#_Gw%5ckjZ6c;z9EKkBQxji~6+`L^TLW'
    'pY+0qt;RNZM-gt(qb9$@n=yKldXc@_4qm3@Gd&}94*utxY0geM_;JvA<z0+1V(Zs1k+Om6kho}dFBcg0zS>ziPU@9iz1sZI4i-n{'
    'e)oR(n<I*pGWSbCMbv*qmZo|nmj`vk9kd0l{C9Q9XGmUd5w1!qmcf|`XV+{Pk;FdI`qB3vr~~?)D!4s|=ui35Ci)RWvaY4r^)YM6'
    '-NG{?p-t*vBoQC)LvrMg>?;q=+~Ip7|1+Ot;wK+pT7{e2WB*YJ?IqD4ln^~uS!r!{{Fs;4x}ZxV+yr&9lD_RI%y8~gJA%V=GM;d+'
    'A?uH00dLSJevuGzw_BDxU)It2#^j-~_#R(~-QW9k`&fCL%pLU}*#+`^H~e~~?G1(WO|JcCk>FuSwhfi$`6>Zwl+xjn4~|$`u3+cn'
    'rZpsQgv|?wkUTKa?-iqKgzLBs-_EBx;#UF}hBWX|d_yTWlKC^qV?V=sUj6HfJLP|u#%k=vvMXl2eT5_+RZwU9@`7+`RaxMdM$^B#'
    'l+@4M1<DNzPNh9sFj}^zEV#)GpS#Q#$oiP@-_7`Nq?FX9YRgI=<F8N3EqXfW!XYcle%@x1-_)&tcU;u_`@cx@Q!-C0E=z{hXAr#)'
    '<oSk-8)EIXrAbExjevjM<9!;6Dunk%Pv>T5{53pMnK>vBCl}VAT@ts#ThhIn_}EE~5NEZwnRCT3GnZIKHN|Q3Jhua%9>S<Nf7^lA'
    'zPMFDkJrtH?8jJI-I{EIv0SBKp>GtHNT^oqHVnnT=Gom2amr%P(YBiF*<}9AbuKYj)N!f9%k@@fdLS2goFjAHQ9uvZ4=gT);`7Q{'
    'p(Zye7;%lf&mcL#CCAyRxQuXew|ZSI5PxEDmozM_ht`uXqz(H`FzSoo0bAlL2`_YPW9`B6OC8I9!^A(smMR_vXu$V?qE~G4))4r6'
    'hDC^7k@Rz7sOFY57Mu4dynUDCYWLOelbVJkztGJ0HJic*zi1=H<41@;akCj{>EV^#J)N0FM}fBJd+|B1A{M&RT&g!l^y0sJP38gO'
    'W8?gzPSS^<a>j0ox<-zC{;8@qKofjFPYxCOn!vp^M%Zd800e~GcqcStfJ;?`GBr$cioy1)t_(BWtK^;%T1tG}T_WgSs3CA1=~vpU'
    'Li)V2aZ+)gJ9L*&ma=?E-a$<PoXS$T*zQ#Ww~hvQ_2d^*r!2u|6Ia1d81WrpLD^ezI>4W0SG6JD0*W4-Xq#Kdz}~Y`ZqG+aeVMP~'
    's|Rf0Q<ug}+W`eEq*`dv5oLs##IOB07K7n`^fiNU'
)

# Exact float64 compressed 233-orbit full-space dual witness for Cyclic (15, 4) H_cyc
CYC_B85 = (
    'c-lRXdpHyNAIIl96i&iar!q;WG7WX2@SQqJI&{I$b8_5L4kxP9O|%ZbrO2&Ftx|HoMJ|=xKa*RGW$u@>*=EeJv0-uO{GQ(*-v7Ve'
    'ujhG1zEo@~=#zo@e1d)a+jXSLyMhh6cSJA}vHkw9cnmGZqVqk|RE2b|B0zDII)+y1h^d;qP!4S<*kx143}F60Z4yz*ulf?B2Mh{b'
    'h(FaxfoMwB9c`Dwcy%@*ccB?l^gocNyyR#HM50AJM+}}OX8kV7!>jzLOUFj?4{Xp#%kF=iCI#8G7(2=LS%?eRW#_+<3wyl2&@)6V'
    'IC73W5o6DV)GrF(tPgOY?O+YRk<MBDadwO+T;I$CA9ukiOpp}xiJfbXBsIXHa_m6Pekt@PXzx{O5rf9<tC|axSuk1AJi;y-f_yH%'
    '_E;thrtaveq#DjbSrFUvaF`b9jMil#)<yth^76!2-QU4<M_bX)&f-;{dy4FJ?YcqG>DQLVwU48T<|UU{VmEY8dR#w56oV`0%x)D|'
    '4jekgO>ipdgkWlD$PP6gY*a2N>RsOofz*q}BlKpdv^qnZ+9HE3u20IMGlt=HL{?%&5(`F-4972@o`yzyyELiuDELRYUMVluB7K>T'
    'jYyvA0QEHz^H`z~LU%?ibrX3oyTR89yCnEuC()1%p$p}XJ<wl2#DVaaTf=P?cp!fZU(cQ&0h4}%wSyKC@D4TuC!bNoil61IC@iBj'
    'nwGmlQ`BkYABoSO?i50fQMfL`PlI6~6%{CpAz){;U25b%@USdAtm#_^IN0aUj@_z9l+*luou*vqClnUwU1UI)NRd>dA%Qj1w2-xn'
    '|G-`QMW4W^Wyn8AF}~c)f#;aJ`j`0p)s7OSt|Mx56VRCaxrGwSMOUJJf3fV(gOF{>N})&FfRa1-Q`OT!h~8BgGUYq4$`wdT<rsGx'
    ';Fq;0k{RZ+u&1M3l*$5dv-NF|qp$%}Z6ny)JPDpU9vYjZ{ZRhQb)m*L8{Hsihg>pQPbz#-xp?#q3)CKMYiLdtfqtTZ{nBXwF8-Ol'
    'ZdpSN$1d4~TMRQ{tOqM0H}-<w-DjE0r8&@tRVsfp(+)X~N`%P#I!O0O4q}}Zfg^7AomSHr410RAYgeYhstV`j-ZTykeB-v)_Dtw~'
    '!Yh1I{{<AE?ed#=&H<dDC2xp74fW)>tAV1wP<@b^&*2L*u)w^0)qypEMx03{1JPZGDW?+Gk|u=QHy5`g9uvZfDqa%Yh$a0cqn#C|'
    'bbzbK`Hy=wP2gYGx)eFyfhvBp)s>GP2Wf6weA&Jlur1M|7(MSnaSD$E<21NnJohmq=5`yHTfTqm5zT=*HqVpcSO<;PE4BNr_&_bU'
    'vb3VJV9=&({Ebrwlm_;sn_{q}S9xXqpF*l(%-_&HH(Ly}NU67P1Rd&4j$bVZYe8o^>q0T<U2y2ZZ=VXYOJPHUQzr2W7dE)L_^hF~'
    'B2B?ye63C~)a_PR76mqepoCLrrYr=jvc_)yU>`(he@K^QaA9HdLVJo98)9>Y-HLQLfSshi2*CEj$^EioH~t9fIbK;3J*PwxczE<F'
    '?I{MUb7cQ$Cobg82OB(It^m5h=_(PG0jE4{^Kp5(sLD)7;oA2RaF1}njF8_UvN_3S?}-MqwX(0%|L-Aalk>isrhz5ljjmU}@8!bv'
    'pv|bkhY2@v5t!JlKByNv<mMRDA>&SE>(?0$*mXs!DOy*7W4aG1A-x@{eD6(dcjyMRQ9HD6r5jphu2#jz_>i)mN=Q#11?$828TVgd'
    'NxzmdO7XFoh@dQG%49-Fpiw4b7vCYBfbi=DEH<1^Jbr4sH3N*!((dJ+9YP6&oSOHP0VI2BG5cdm9pro6)Rb4mlDu%N`!=F3bnrw)'
    'V##MA(5Q2A=eKddGUEPT@k1u!PzLl%nw3dGs+Ljzz5NC8POF8*EOf$^2S@kKkC(yjDpyuiU<2ZjmvzHVc7dtIhe<trBNWA@+SmPu'
    '34TKZRa<dbQf{%~o-E8;_@sVoQ@x}E82*A+l7(3mz2u${m&k;lziQHlZhQvS9j;j?TV{}(6Yh<-@EhQKHO%x%D-hN@bDK5(1CU=<'
    '84M;Bqe1<W^hrN4$lNS^aYaHzO>s0@JimyH9&J(hv8Wym6BhZeRap?V^z>#0MTY+1s3c9e@F7{Uw)9#?C;am8%7MVVLBQXza2qj`'
    'p$nFew<0PN&5R!YH18(>gO7px7aW90qt}qvIrj}^!4GkJkpx}#OSHFcl_Fc8j{`<RF382yyu*K(M+aBZ?bx^HQQ2kjnXf4_^gXmF'
    '%>1Jm*<>7z@O1iybUt^wx3<zz&7X|$R)+~>9d;+l?vemaDvECyF0#-=)kJDy<QV!Fjoj`g'
)


def part1_h15_4_hub_glue():
    print("\n=== PART 1: Thm G77(a) — Zero-Solver-Trust 1.97B-Coset Contraction of H_{15,4}^{hub_glue} ===")
    t0 = time.time()
    u5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int8)

    def get_e_hub(x0):
        p1 = (2 * (x0 + 2 * u5[:, 0] + u5[:, 1] + 2 * u5[:, 2])) % 7
        p2 = (2 * (x0 + 2 * u5[:, 0] + u5[:, 3] + 2 * u5[:, 4])) % 7
        ok = ((p1 == 0) | (p1 == 1) | (p1 == 6)) & ((p2 == 0) | (p2 == 1) | (p2 == 6))
        E = u5[ok]
        wt = (1 if x0 else 0) + np.sum(E != 0, axis=1) + (p1[ok] != 0) + (p2[ok] != 0)
        return E, wt

    E0, wt0 = get_e_hub(0)
    E1, wt1 = get_e_hub(1)
    assert len(E0) == 41 and len(E1) == 48

    # Verify exact parity-check matrix of H_{15,4}^{hub_glue}: active-free and min_wt == 5 (Patch F24-2)
    H_hub = np.array([
        [1, 2, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, 2, 0, 0, 1, 2, 0, 3, 0, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0, 0, 2, 1, 2, 0, 0, 3, 0],
        [1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 1, 2, 0, 3],
    ], dtype=np.int64)
    idx4 = np.arange(1, 7 ** 4, dtype=np.int64)
    C4 = np.column_stack([(idx4 // (7 ** j)) % 7 for j in range(4)])
    cw_hub = (C4 @ H_hub) % 7
    assert int(np.sum(np.all((cw_hub == 0) | (cw_hub == 1) | (cw_hub == 6), axis=1))) == 0
    min_wt_hub = int(np.count_nonzero(cw_hub, axis=1).min())
    assert min_wt_hub == 5

    E0_t = [tuple(int(x) for x in e) for e in E0]
    E0_idx = {t: i for i, t in enumerate(E0_t)}
    E1_t = [tuple(int(x) for x in e) for e in E1]
    E1_idx = {t: i for i, t in enumerate(E1_t)}

    def swap_blk(t):
        return (t[0], t[3], t[4], t[1], t[2])

    def neg_blk(t):
        return tuple((-x) % 7 for x in t)

    sw0 = [E0_idx[swap_blk(t)] for t in E0_t]
    ng0 = [E0_idx[neg_blk(t)] for t in E0_t]
    sw1 = [E1_idx[swap_blk(t)] for t in E1_t]

    orb0 = {}
    for i in range(41):
        for j in range(41):
            if i == 0 and j == 0:
                continue
            imgs = []
            for a, b in ((i, j), (j, i)):
                for aa in (a, sw0[a]):
                    for bb in (b, sw0[b]):
                        imgs.append((aa, bb))
                        imgs.append((ng0[aa], ng0[bb]))
            orb0.setdefault(min(imgs), []).append((i, j))

    orb1 = {}
    for i in range(48):
        for j in range(48):
            imgs = []
            for a, b in ((i, j), (j, i)):
                for aa in (a, sw1[a]):
                    for bb in (b, sw1[b]):
                        imgs.append((aa, bb))
            orb1.setdefault(min(imgs), []).append((i, j))

    orb0_l = [orb0[k] for k in sorted(orb0.keys())]
    orb1_l = [orb1[k] for k in sorted(orb1.keys())]
    assert len(orb0_l) == 182 and len(orb1_l) == 465 and len(orb0_l) + len(orb1_l) == 647

    x_dual = np.frombuffer(zlib.decompress(base64.b85decode(HUB_B85)), dtype="<f8")
    assert len(x_dual) == 647

    D0 = np.zeros((41, 41), dtype=np.float64)
    for k, pairs in enumerate(orb0_l):
        v = x_dual[k]
        for i, j in pairs:
            D0[i, j] = v
    D1 = np.zeros((48, 48), dtype=np.float64)
    for k, pairs in enumerate(orb1_l):
        v = x_dual[len(orb0_l) + k]
        for i, j in pairs:
            D1[i, j] = v

    assert D0[0, 0] == 0.0
    assert np.allclose(D0, D0.T, atol=0.0) and np.allclose(D1, D1.T, atol=0.0)
    e0_sum = float(D0.sum())
    e1_sum = float(2.0 * D1.sum())
    dpsi0 = e0_sum + e1_sum
    assert abs(dpsi0 - 0.60765245) < 1e-6

    # SVD Cross-Block Entanglement Anatomy
    s0 = np.linalg.svd(D0, compute_uv=False)
    s1 = np.linalg.svd(D1, compute_uv=False)
    rk1_0, rk2_0 = float(s0[0] ** 2 / np.sum(s0 ** 2)), float(np.sum(s0[:2] ** 2) / np.sum(s0 ** 2))
    rk1_1, rk2_1 = float(s1[0] ** 2 / np.sum(s1 ** 2)), float(np.sum(s1[:2] ** 2) / np.sum(s1 ** 2))
    print(f"  Witness unpacked: 647 orbits (182 E0xE0 + 465 E1xE1), dpsi(0)={dpsi0:.8f} (E0={e0_sum:+.6f}, E1={e1_sum:+.6f})")
    print(f"  SVD D0 top4={np.round(s0[:4], 5)} (rk1={100*rk1_0:.2f}%, rk2={100*rk2_0:.2f}%)")
    print(f"  SVD D1 top4={np.round(s1[:4], 5)} (rk1={100*rk1_1:.2f}%, rk2={100*rk2_1:.2f}%)")

    # Exact Phi0, Phi1 across all 7^5 = 16,807 block cosets -> 7 * 16807^2 = 1,977,326,743 total cosets
    st5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    arr0 = np.zeros(7 ** 5, dtype=np.float64)
    np.add.at(arr0, E0.astype(np.int64) @ st5, ALPHA1 ** wt0)
    arr1 = np.zeros(7 ** 5, dtype=np.float64)
    np.add.at(arr1, E1.astype(np.int64) @ st5, ALPHA1 ** wt1)
    Phi0 = np.fft.fftn(arr0.reshape((7,) * 5)).real.ravel()
    Phi1 = np.fft.fftn(arr1.reshape((7,) * 5)).ravel()
    psi0_at_0 = float(Phi0[0] ** 2 + (2.0 / ALPHA1) * (Phi1[0].real ** 2))
    lovasz_psi0 = (7 ** 11) / (TH7 ** 15)
    assert abs(psi0_at_0 - lovasz_psi0) < 1e-10

    all5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)
    F0_all = np.exp(-2j * np.pi * ((all5 @ E0.T) % 7) / 7.0)
    F1_all = np.exp(-2j * np.pi * ((all5 @ E1.T) % 7) / 7.0)
    A0 = F0_all @ D0
    A1 = F1_all @ D1

    # Full zero-solver-trust single-pass scan over ALL 7^11 = 1,977,326,743 cosets
    # (xi0 in 0..3 covers 0..6 by conjugate symmetry), verifying BOTH exact eps_* AND
    # explicit nonnegativity at fixed eps_cert = 2.05e-4 < 0.9 * eps_*!
    eps_cert = 2.05e-4
    eps_star = 1e9
    min_z = 1e9
    min_psi_all = 1e9
    n_zero_half = 0
    total_checked = 0
    worst_coset = None
    B = 420
    for i0 in range(0, 7 ** 5, B):
        i1 = min(7 ** 5, i0 + B)
        M0 = (A0[i0:i1] @ F0_all.T).real
        M1 = A1[i0:i1] @ F1_all.T
        P0 = np.outer(Phi0[i0:i1], Phi0)
        P1 = np.outer(Phi1[i0:i1], Phi1)
        for xi0 in range(4):
            mult = 1 if xi0 == 0 else 2
            psi0_b = P0 + (2.0 / ALPHA1) * np.real(W7[xi0] * P1)
            dpsi_b = M0 + 2.0 * np.real(W7[xi0] * M1)
            total_checked += mult * psi0_b.size
            cm = float((psi0_b + eps_cert * dpsi_b).min())
            if cm < min_psi_all:
                min_psi_all = cm
            z_mask = psi0_b <= 1e-12
            if np.any(z_mask):
                n_zero_half += mult * int(np.sum(z_mask))
                mz = float(dpsi_b[z_mask].min())
                if mz < min_z:
                    min_z = mz
            neg_mask = (~z_mask) & (dpsi_b < -1e-12)
            if np.any(neg_mask):
                ratios = psi0_b[neg_mask] / (-dpsi_b[neg_mask])
                rmin = float(ratios.min())
                if rmin < eps_star:
                    eps_star = rmin
                    idx_m = int(np.argmin(ratios))
                    worst_coset = (xi0, float(psi0_b[neg_mask][idx_m]), float(dpsi_b[neg_mask][idx_m]))
    assert total_checked == 7 ** 11
    assert min_z >= -1e-11 and eps_star > 2.28e-4 and eps_cert < 0.9 * eps_star
    eta_shift = max(0.0, -min_psi_all)
    assert eta_shift < 1e-12
    psi_0_new = psi0_at_0 + eps_cert * dpsi0
    theta_ub = (7 ** 11) * (1.0 + eta_shift) / (psi_0_new + eta_shift)
    th7_15 = TH7 ** 15
    kappa = theta_ub / th7_15
    assert theta_ub < th7_15 and kappa < 0.999996
    print(f"  EXACT 1,977,326,743-coset scan ({time.time()-t0:.2f}s): |Z(H)|={n_zero_half:,}, min_Z={min_z:+.3e}")
    print(f"  EXACT eps_*={eps_star:.8e} (worst: xi0={worst_coset[0]}, psi0={worst_coset[1]:.4e}, dpsi={worst_coset[2]:+.4e})")
    print(f"  At eps_cert={eps_cert:.8e} (< 0.9*eps_*): min_Psi={min_psi_all:+.3e}, eta_shift={eta_shift:.3e}")
    print(f"  CERTIFIED STRICT BOUND: theta <= {theta_ub:.6f} < {th7_15:.6f} = TH7^15 (kappa <= {kappa:.10f}, drop={100*(1-kappa):.6f}%) [PASS]")

    del F0_all, F1_all, A0, A1
    gc.collect()


def poly_div_f7(num, den):
    num = list(num)
    den = list(den)
    while len(den) > 1 and den[-1] == 0:
        den.pop()
    inv_lc = pow(den[-1], 5, 7)
    d = len(den) - 1
    q = [0] * max(1, len(num) - d)
    for i in range(len(num) - 1, d - 1, -1):
        c = (num[i] * inv_lc) % 7
        q[i - d] = c
        if c:
            for j in range(d + 1):
                num[i - d + j] = (num[i - d + j] - c * den[j]) % 7
    while len(num) > 1 and num[-1] == 0:
        num.pop()
    return q, num


def part2_cyclic_14_15():
    print("\n=== PART 2: Thm G77(b)-(c) — Exhaustive Cyclic (14,4)/(15,4) & 1.97B-Coset Contraction of H_cyc ===")
    t0 = time.time()

    # 1. Exhaustive degree-4 divisors of x^14 - 1 and x^15 - 1 over F_7
    idx4 = np.arange(1, 7 ** 4, dtype=np.int64)
    C4 = np.column_stack([(idx4 // (7 ** j)) % 7 for j in range(4)])

    for n_len, exp_div, exp_af in ((14, 5, 0), (15, 3, 2)):
        xn_m1 = [6] + [0] * (n_len - 1) + [1]
        divs = []
        af_list = []
        for c0, c1, c2, c3 in itertools.product(range(7), repeat=4):
            g = [c0, c1, c2, c3, 1]
            h, rem = poly_div_f7(xn_m1, g)
            if rem == [0]:
                divs.append(g)
                H = np.zeros((4, n_len), dtype=np.int64)
                for i in range(4):
                    for j, coef in enumerate(h):
                        H[i, (i + j) % n_len] = coef
                cw = (C4 @ H) % 7
                n_act = int(np.sum(np.all((cw == 0) | (cw == 1) | (cw == 6), axis=1)))
                mw = int(np.count_nonzero(cw, axis=1).min())
                if n_act == 0:
                    af_list.append((g, h, mw))
        assert len(divs) == exp_div and len(af_list) == exp_af
        print(f"  Cyclic ({n_len}, 4) over F_7: {len(divs)} deg-4 divisors, {len(af_list)}/{len(divs)} active-free"
              + (f" -> {[ (g, f'min_wt={mw}') for g, _, mw in af_list ]}" if af_list else ""))

    # 2. Exact structure & 1,977,326,743-coset strict interior contraction of H_cyc (g = [2,1,4,2,1])
    u0 = np.array([4, 1, 2, 4, 1], dtype=np.int64)
    x15m1 = [6] + [0] * 14 + [1]
    h_poly, rem = poly_div_f7(x15m1, [2, 1, 4, 2, 1])
    assert rem == [0]
    H_cyc = np.zeros((4, 15), dtype=np.int64)
    for i in range(4):
        for j, coef in enumerate(h_poly):
            H_cyc[i, (i + j) % 15] = coef
    assert np.array_equal(H_cyc[:, 5:10], (2 * H_cyc[:, :5]) % 7)
    assert np.array_equal(H_cyc[:, 10:15], (4 * H_cyc[:, :5]) % 7)
    assert np.all((H_cyc[:, :5] @ u0) % 7 == 0)

    # Exact DP zero-coset count & 100% pure-zero surjection check
    pair_b1 = np.array([b1 for b1 in range(7) for b2 in range(7)], dtype=np.int64)
    pair_b2 = np.array([b2 for b1 in range(7) for b2 in range(7)], dtype=np.int64)
    pair_w = np.zeros((49, 7), dtype=np.float64)
    pair_mask = np.zeros(49, dtype=np.uint8)
    for pid in range(49):
        b1, b2 = int(pair_b1[pid]), int(pair_b2[pid])
        m = 0
        for x in range(7):
            w = F7[x] * F7[(2 * x + b1) % 7] * F7[(4 * x + b2) % 7]
            pair_w[pid, x] = w
            if w > 0.0:
                m |= (1 << x)
        pair_mask[pid] = m

    rm_tbl, rw_tbl = {}, {}
    for u in (1, 2, 4):
        rm = np.zeros(49, dtype=np.uint8)
        rw = np.zeros((49, 7), dtype=np.float64)
        for pid in range(49):
            for x in range(7):
                r = (u * x) % 7
                rw[pid, r] = pair_w[pid, x]
                if (pair_mask[pid] >> x) & 1:
                    rm[pid] |= (1 << r)
        rm_tbl[u] = rm
        rw_tbl[u] = rw

    conv = np.zeros((128, 128), dtype=np.uint8)
    for m1 in range(128):
        for m2 in range(128):
            out = 0
            for a in range(7):
                if (m1 >> a) & 1:
                    out |= ((m2 << a) | (m2 >> (7 - a))) & 0x7F
            conv[m1, m2] = out

    dp = np.zeros(128, dtype=np.int64)
    dp[1] = 1
    for j in range(5):
        u = int(u0[j])
        vals, cnts = np.unique(rm_tbl[u], return_counts=True)
        ndp = np.zeros(128, dtype=np.int64)
        for st in np.nonzero(dp)[0]:
            for rm_v, mult in zip(vals, cnts):
                ndp[int(conv[st, rm_v])] += dp[st] * int(mult)
        dp = ndp
    z_count = sum(int(dp[st]) * (7 - bin(int(st)).count("1")) for st in range(128))
    assert z_count == 3230766 and int(dp.sum()) * 7 == 7 ** 11

    # Pure-zero surjection check (all 7^5 = 16,807 tuples s = b1 + b2 appear in Z(H_cyc)!)
    min_rm_by_ru = {}
    for u in (1, 2, 4):
        for r in range(7):
            rms = sorted(set(int(rm_tbl[u][pid]) for pid in range(49) if (pair_b1[pid] + pair_b2[pid]) % 7 == r))
            min_rm_by_ru[(r, u)] = [m for m in rms if not any((m2 != m and (m2 & m) == m2) for m2 in rms)]
    n_surj = 0
    for idx in range(7 ** 5):
        s = [(idx // (7 ** j)) % 7 for j in range(5)]
        cur = {1}
        for j in range(5):
            nxt = set()
            for m1 in cur:
                for m2 in min_rm_by_ru[(s[j], int(u0[j]))]:
                    cm = int(conv[m1, m2])
                    if cm != 0x7F:
                        nxt.add(cm)
            cur = nxt
            if not cur:
                break
        if cur:
            n_surj += 1
    assert n_surj == 7 ** 5
    print(f"  H_cyc exact DP |Z(H_cyc)| = {z_count:,} / {7**11:,} ({100*z_count/(7**11):.6f}%), pure-zero surjection = {n_surj}/{7**5} (100%) [PASS]")

    # Build all 6,386 edges and 233 C_15 x {+-1} orbits
    trip_by_r = {r: [] for r in range(7)}
    for a in (0, 1, 6):
        for b in (0, 1, 6):
            for c in (0, 1, 6):
                trip_by_r[(a + 2 * b + 4 * c) % 7].append((a, b, c))

    edges_all = []
    for c_mult in range(7):
        target = (c_mult * u0) % 7
        for comb in itertools.product(*[trip_by_r[int(t)] for t in target]):
            e = [0] * 15
            for j in range(5):
                e[j], e[j + 5], e[j + 10] = comb[j]
            if any(e):
                edges_all.append(tuple(e))
    edges_arr = np.array(edges_all, dtype=np.int64)
    assert len(edges_arr) == 6386 and np.all((edges_arr @ H_cyc.T) % 7 == 0)

    orbits = {}
    for e in edges_all:
        best = None
        for s in range(15):
            sh = e[s:] + e[:s]
            if best is None or sh < best:
                best = sh
            neg = tuple((7 - x) % 7 for x in sh)
            if neg < best:
                best = neg
        orbits.setdefault(best, []).append(e)
    orb_keys = sorted(orbits.keys())
    orb_lists = [np.array(orbits[k], dtype=np.int64) for k in orb_keys]
    assert len(orb_lists) == 233
    orb_sizes = np.array([len(v) for v in orb_lists], dtype=np.float64)
    edge_orb_map = {tuple(row): k for k, elist in enumerate(orb_lists) for row in elist}

    psi0_at_0 = 1.0 + float(np.sum(ALPHA1 ** np.count_nonzero(edges_arr, axis=1)))
    assert abs(psi0_at_0 - (7 ** 11) / (TH7 ** 15)) < 1e-10

    y_orb = np.frombuffer(zlib.decompress(base64.b85decode(CYC_B85)), dtype="<f8")
    assert len(y_orb) == 233
    dpsi0 = float(y_orb.sum())
    assert abs(dpsi0 - 1.0) < 1e-10
    w_orb = y_orb / orb_sizes

    # Precompute factored evaluation tables over all 49^3 x 49^2 x 7 = 1,977,326,743 cosets
    p0 = np.repeat(np.arange(49), 49 * 49)
    p1 = np.tile(np.repeat(np.arange(49), 49), 49)
    p2 = np.tile(np.arange(49), 49 * 49)
    q3 = np.repeat(np.arange(49), 49)
    q4 = np.tile(np.arange(49), 49)

    F_u = {u: np.fft.ifft(rw_tbl[u], axis=1) * 7.0 for u in (1, 2, 4)}
    FL = F_u[4][p0] * F_u[1][p1] * F_u[2][p2]
    FR = F_u[4][q3] * F_u[1][q4]
    # Conjugate symmetry in k: k=0 real, k=1..3 paired with 6..4!
    FL0 = FL[:, 0].real.copy()
    FL13 = FL[:, 1:4].copy()
    FR0 = FR[:, 0].real.copy()
    FR13 = FR[:, 1:4].copy()
    Zneg13 = np.array([[np.exp(-2j * np.pi * k * s0 / 7.0) for s0 in range(7)] for k in (1, 2, 3)])
    inv_7H = 1.0 / (7.0 * (7 ** 4))

    fac_meta = {}
    PhiR_all = {}
    W_mats = {}
    for c_mult in (0, 1, 2, 3):
        target = (c_mult * u0) % 7
        L_pats = list(itertools.product(*[trip_by_r[int(target[j])] for j in (0, 1, 2)]))
        R_pats = list(itertools.product(*[trip_by_r[int(target[j])] for j in (3, 4)]))
        orb_mat = np.full((len(L_pats), len(R_pats)), -1, dtype=np.int64)
        for il, lp in enumerate(L_pats):
            for ir, rp in enumerate(R_pats):
                e = [0] * 15
                for j in range(3):
                    e[j], e[j + 5], e[j + 10] = lp[j]
                for j in range(2):
                    e[j + 3], e[j + 8], e[j + 13] = rp[j]
                if any(e):
                    orb_mat[il, ir] = edge_orb_map[tuple(e)]
        fac_meta[c_mult] = L_pats
        W_mats[c_mult] = np.where(orb_mat >= 0, w_orb[np.maximum(orb_mat, 0)], 0.0)
        PR = np.empty((49 ** 2, len(R_pats)), dtype=np.complex128)
        for ir, rp in enumerate(R_pats):
            ph = (rp[0][1] * pair_b1[q3] + rp[0][2] * pair_b2[q3]
                  + rp[1][1] * pair_b1[q4] + rp[1][2] * pair_b2[q4]) % 7
            PR[:, ir] = ZETA7[ph]
        PhiR_all[c_mult] = PR

    t_scan = time.time()
    eps_star = 1e9
    min_z_full = 1e9
    n_zero_scan = 0
    total_checked = 0
    worst_info = None
    LB, RB = 24000, 160
    for l0 in range(0, 49 ** 3, LB):
        l1 = min(49 ** 3, l0 + LB)
        p0c, p1c, p2c = p0[l0:l1], p1[l0:l1], p2[l0:l1]
        AL_c = {}
        for c in (0, 1, 2, 3):
            L_pats = fac_meta[c]
            PL = np.empty((l1 - l0, len(L_pats)), dtype=np.complex128)
            for il, lp in enumerate(L_pats):
                ph = (lp[0][1] * pair_b1[p0c] + lp[0][2] * pair_b2[p0c]
                      + lp[1][1] * pair_b1[p1c] + lp[1][2] * pair_b2[p1c]
                      + lp[2][1] * pair_b1[p2c] + lp[2][2] * pair_b2[p2c]) % 7
                PL[:, il] = ZETA7[ph]
            AL_c[c] = PL @ W_mats[c]
        FL0_c = FL0[l0:l1]
        FL13_c = FL13[l0:l1]
        for r0 in range(0, 49 ** 2, RB):
            r1 = min(49 ** 2, r0 + RB)
            G0 = (AL_c[0] @ PhiR_all[0][r0:r1].T).real
            G1 = AL_c[1] @ PhiR_all[1][r0:r1].T
            G2 = AL_c[2] @ PhiR_all[2][r0:r1].T
            G3 = AL_c[3] @ PhiR_all[3][r0:r1].T
            P0_dc = np.outer(FL0_c, FR0[r0:r1])
            FR13_b = FR13[r0:r1]
            for s0 in range(7):
                psi0_b = (P0_dc + 2.0 * (FL13_c @ (FR13_b * Zneg13[:, s0]).T).real) * inv_7H
                dpsi_b = (G0
                          + 2.0 * (G1 * ZETA7[s0]).real
                          + 2.0 * (G2 * ZETA7[(2 * s0) % 7]).real
                          + 2.0 * (G3 * ZETA7[(3 * s0) % 7]).real)
                total_checked += psi0_b.size
                z_mask = psi0_b <= 1e-13
                if np.any(z_mask):
                    n_zero_scan += int(np.sum(z_mask))
                    mz = float(dpsi_b[z_mask].min())
                    if mz < min_z_full:
                        min_z_full = mz
                neg_mask = (~z_mask) & (dpsi_b < -1e-13)
                if np.any(neg_mask):
                    ratios = psi0_b[neg_mask] / (-dpsi_b[neg_mask])
                    rmin = float(ratios.min())
                    if rmin < eps_star:
                        eps_star = rmin
                        im = int(np.argmin(ratios))
                        worst_info = (s0, float(psi0_b[neg_mask][im]), float(dpsi_b[neg_mask][im]))

    assert total_checked == 7 ** 11 and n_zero_scan == 3230766
    assert min_z_full > 0.0335 and eps_star > 1.618e-3
    eps_safe = 0.9 * eps_star
    # Since min_z_full > 0 and eps_safe < eps_star, Psi_new(xi) > 0 STRICTLY for ALL 1.97B cosets (eta == 0)!
    theta_ub = (7 ** 11) / (psi0_at_0 + eps_safe * dpsi0)
    th7_15 = TH7 ** 15
    kappa = theta_ub / th7_15
    assert theta_ub < th7_15 and kappa < 0.99996
    print(f"  EXACT 1,977,326,743-coset scan ({time.time()-t_scan:.2f}s): |Z(H_cyc)|={n_zero_scan:,}, STRICT min_Z={min_z_full:+.6e} > 0 (eta=0!)")
    print(f"  EXACT eps_*={eps_star:.8e} (worst: s0={worst_info[0]}, psi0={worst_info[1]:.4e}, dpsi={worst_info[2]:+.4e})")
    print(f"  CERTIFIED STRICT BOUND: theta <= {theta_ub:.6f} < {th7_15:.6f} = TH7^15 (kappa <= {kappa:.10f}, drop={100*(1-kappa):.6f}%) [PASS]")
    del FL, FR, FL13, FR13, PhiR_all
    gc.collect()


def part3_shifted_dual_and_anisotropic_collapse():
    print("\n=== PART 3: Thm G78(a)-(b) — Shifted Collective Dual B_shift^(beta), 1-Cut Law & Wild2 U_rep Collapse ===")
    t0 = time.time()

    # 1. HeavyEdge Branch-3 census on (10,4), (12,5), (13,5) [dim(U) = n - r]
    for (n, r, mw, target_cnt, seed) in ((10, 4, 6, 10, 101), (12, 5, 7, 8, 202), (13, 5, 7, 4, 303)):
        k = n - r
        rng = np.random.default_rng(seed)
        X_free = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)[1:]
        w_free = np.count_nonzero(X_free, axis=1)
        st_k = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
        idx_free = X_free @ st_k
        r_hoff, b_a1_l, b_sh1_l, b_sh85_l, cut_rat_l, cut_ub_l, nE_l = [], [], [], [], [], [], []
        for _ in range(30000):
            P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
            X_piv = (-X_free @ P.T) % 7
            ok = np.all((X_piv == 0) | (X_piv == 1) | (X_piv == 6), axis=1)
            nE = int(np.sum(ok))
            if nE < 14:
                continue
            wts = w_free[ok] + np.count_nonzero(X_piv[ok], axis=1)
            if int(wts.min()) < mw:
                continue
            E_f = X_free[ok]
            E_idx = idx_free[ok]
            arr1 = np.zeros(7 ** k, dtype=np.float64)
            np.add.at(arr1, E_idx, 1.0)
            spec1 = np.fft.fftn(arr1.reshape((7,) * k)).real.ravel()
            spec1[0] = 0.0
            imin = int(np.argmin(spec1))
            m1 = float(-spec1[imin])
            r_hoff.append(m1 / nE)
            nE_l.append(nE)
            b_a1_l.append(((7 ** k) / (1.0 + float(np.sum(ALPHA1 ** wts)))) ** (1.0 / n))
            b_sh1_l.append(((7 ** k) * m1 / (m1 + nE)) ** (1.0 / n))
            w85 = 0.85 ** wts
            arr85 = np.zeros(7 ** k, dtype=np.float64)
            np.add.at(arr85, E_idx, w85)
            spec85 = np.fft.fftn(arr85.reshape((7,) * k)).real.ravel()
            spec85[0] = 0.0
            m85 = float(-spec85.min())
            b_sh85_l.append(((7 ** k) * m85 / (m85 + float(w85.sum()))) ** (1.0 / n))
            chi_star = np.array([(imin // int(st_k[j])) % 7 for j in range(k)], dtype=np.int64)
            in_hyp = int(np.sum((E_f @ chi_star) % 7 == 0))
            ub = ((-C3) - m1 / nE) / (1.0 - C3)
            assert in_hyp / nE <= ub + 1e-12
            cut_rat_l.append(in_hyp / nE)
            cut_ub_l.append(ub)
            if len(nE_l) >= target_cnt:
                break
        assert len(nE_l) == target_cnt
        if (n, r) == (13, 5):
            assert max(b_sh85_l) < 3.0625
        print(f"  HeavyEdge ({n},{r}) [dim={k}, R={r/n:.4f}, N={len(nE_l)}, med|E|={int(np.median(nE_l))}]: "
              f"Hoff|lam|/|E|={np.median(r_hoff):.4f}, B_a1={np.median(b_a1_l):.4f}, "
              f"B_sh(1.0)={np.median(b_sh1_l):.4f}, B_sh(0.85)={np.median(b_sh85_l):.4f} (max={max(b_sh85_l):.4f}), "
              f"1-cut={np.median(cut_rat_l):.4f} <= ub={np.median(cut_ub_l):.4f}")

    # 2. Exact Edge-Span Factorization & +-1-Column Anisotropic Collapse on Wild2 U_rep = Delta_3(C_7^3) + U_EF(9,1)
    n_rep = 18
    G_rep = np.zeros((4, n_rep), dtype=np.int64)
    G_rep[0, 0:3] = 1
    G_rep[1, 3:6] = 1
    G_rep[2, 6:9] = 1
    G_rep[3, 9:14] = 1
    G_rep[3, 14:18] = 2
    idx4 = np.arange(1, 7 ** 4, dtype=np.int64)
    C4 = np.column_stack([(idx4 // (7 ** j)) % 7 for j in range(4)])
    U_rep = (C4 @ G_rep) % 7
    E_rep = U_rep[np.all((U_rep == 0) | (U_rep == 1) | (U_rep == 6), axis=1)]
    assert len(E_rep) == 26

    # RREF of E_rep over F_7 -> basis of W_E = span(E_U)
    A = E_rep.copy() % 7
    row = 0
    for col in range(n_rep):
        if row >= len(A):
            break
        nz = np.nonzero(A[row:, col])[0]
        if len(nz) == 0:
            continue
        p = row + int(nz[0])
        if p != row:
            A[[row, p]] = A[[p, row]]
        A[row] = (A[row] * pow(int(A[row, col]), 5, 7)) % 7
        for i in range(len(A)):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % 7
        row += 1
    W_basis = A[:row]
    dim_WE = len(W_basis)
    col_groups = {}
    for j in range(n_rep):
        col = W_basis[:, j]
        if not np.any(col):
            continue
        key = min(tuple(col.tolist()), tuple(((-col) % 7).tolist()))
        col_groups.setdefault(key, []).append(j)
    assert dim_WE == 3 and len(col_groups) == 3

    B_a1 = (7 ** 4) / (1.0 + float(np.sum(ALPHA1 ** np.count_nonzero(E_rep, axis=1))))
    idx3 = np.arange(7 ** 3, dtype=np.int64)
    chi3 = np.column_stack([(idx3 // (7 ** j)) % 7 for j in range(3)])
    lam_min = float(np.sum(COS7[(chi3 @ E_rep[:, [0, 3, 6]].T) % 7], axis=1).min())
    B_hoff = (7 ** 4) * (-lam_min) / (len(E_rep) - lam_min)
    E_col = E_rep[:, [grp[0] for grp in col_groups.values()]]
    B_aniso = (7 ** (4 - dim_WE)) * (7 ** dim_WE) / (1.0 + float(np.sum(ALPHA1 ** np.count_nonzero(E_col, axis=1))))
    exact_th = 7.0 * (TH7 ** 3)
    assert abs(B_aniso - exact_th) < 1e-10
    print(f"  Wild2 U_rep=Delta_3(C_7^3)+U_EF(9,1): dim(W_E)={dim_WE}, [U:W_E]=7, 3 +-1-blocks")
    print(f"  B_a1={B_a1:.4f} | B_Hoff={B_hoff:.4f} | B_aniso={B_aniso:.6f} == exact 7*TH7^3 ({exact_th:.6f}) [PASS] ({time.time()-t0:.2f}s)")


def part4_equalized_phi3_and_bernoulli_kernel():
    print("\n=== PART 4: Thm G78(c) — 4-Triple Equalized phi3_eq, Zero-Truncated Bernoulli Psi_3^(d) & G1 Audit ===")
    t0 = time.time()

    # 1. Exact closed-form 4-triple equalized distribution on A_1 x (B_1 cap C_1) x A_1
    M3 = np.array([
        [1.0, 2.0, 1.0],
        [C2 - 1.0, C1 + C2 - 2.0 * C3, C2 - C3],
        [0.0, C1 - C3, C2 - C1],
    ], dtype=np.float64)
    w1, w2, w3 = np.linalg.solve(M3, np.array([1.0, 0.0, 0.0]))
    w4 = w2
    assert w1 > 0 and w2 > 0 and w3 > 0 and abs(w1 - w2 - w3) < 1e-14
    eta_eq = float(w1 + (1.0 - w1) * C3)
    q_eq = (-eta_eq) / (1.0 - eta_eq)
    trips_eq = [((5, 0, 2), w1), ((5, 3, 6), w2), ((5, 4, 5), w3), ((6, 3, 5), w4)]

    # Verify strict membership in A_1 x (B_1 cap C_1) x A_1 (u, w in {1,2,5,6}, v in {0,3,4}, u+v+w = 0 mod 7)
    for (u, v, w), _ in trips_eq:
        assert u in (1, 2, 5, 6) and v in (0, 3, 4) and w in (1, 2, 5, 6) and (u + v + w) % 7 == 0

    grid_eq = np.array([[sum(wt * COS7[(u * a + v * b) % 7] for (u, v, _), wt in trips_eq)
                         for b in range(7)] for a in range(7)], dtype=np.float64)
    for a in (0, 1, 6):
        for b in (0, 1, 6):
            if a or b:
                assert abs(grid_eq[a, b] - eta_eq) < 1e-14
    assert abs(grid_eq[0, 0] - 1.0) < 1e-14
    ne_vals = [grid_eq[a, b] for a in range(7) for b in range(7) if (a not in (0, 1, 6) or b not in (0, 1, 6))]
    print(f"  Exact 4-triple equalized weights: w1={w1:.10f}, w2=w4={w2:.10f}, w3={w3:.10f}")
    print(f"  ALL 8 edge pairs == eta_eq={eta_eq:.12f} (1.72x G75(a)'s -0.054958), q_*={q_eq:.12f}, 1/q_*={1/q_eq:.6f}")
    print(f"  1D non-edge range: [{min(ne_vals):+.6f}, {max(ne_vals):+.6f}]")

    # 2. Verify Zero-Truncated Bernoulli Psi_3^(d) IDENTICALLY across ALL 3^(2*4) - 1 = 6,560 nonzero edge pairs on n=4!
    n_t = 4
    d_t = n_t - 1
    expected_val = -(q_eq ** (d_t + 1)) / (1.0 - q_eq ** (d_t + 1))
    shifted_grid = q_eq + (1.0 - q_eq) * grid_eq
    ep = np.array(list(itertools.product([0, 1, 6], repeat=n_t)), dtype=np.int64)
    # Vectorized over all 81 x 81 pairs except (0, 0)
    vals_4 = np.ones((len(ep), len(ep)), dtype=np.float64)
    for j in range(n_t):
        vals_4 *= shifted_grid[ep[:, j][:, None], ep[:, j][None, :]]
    psi_mat = (vals_4 - (q_eq ** (d_t + 1))) / (1.0 - (q_eq ** (d_t + 1)))
    assert abs(psi_mat[0, 0] - 1.0) < 1e-14
    psi_nz = psi_mat.ravel()[1:]
    max_err = float(np.max(np.abs(psi_nz - expected_val)))
    assert max_err < 1e-15
    print(f"  EXACT Zero-Truncated Bernoulli Psi_3^(d=3) over ALL 6,560 nonzero edge pairs on n=4: "
          f"const == {expected_val:+.10e} (max_err={max_err:.2e}) [PASS]")

    # 3. Sharp Gate G1 (C_5) impossibility on strict A_5 x B_5 x A_5
    t5 = [(u, v, (-u - v) % 5) for u in (1, 4) for v in (0, 2, 3) if ((-u - v) % 5) in (1, 4)]
    ep5 = [(a, b) for a in (0, 1, 4) for b in (0, 1, 4) if a or b]
    M5_1d = np.array([[COS5[(u * a + v * b) % 5] for (u, v, _) in t5] for (a, b) in ep5])
    c_lp = np.zeros(len(t5) + 1)
    c_lp[-1] = 1.0
    res5_1d = linprog(c_lp, A_ub=np.hstack([M5_1d, -np.ones((8, 1))]), b_ub=np.zeros(8),
                      A_eq=np.array([[1.0] * len(t5) + [0.0]]), b_eq=np.array([1.0]),
                      bounds=[(0.0, 1.0)] * len(t5) + [(None, None)], method="highs")
    assert res5_1d.success and abs(res5_1d.fun - np.cos(2.0 * np.pi / 5.0)) < 1e-12
    print(f"  Gate G1 (C_5) 1D strict A_5 x B_5 x A_5 minimax = {res5_1d.fun:+.8f} == +cos(2pi/5) > 0 (IMPOSSIBLE on C_5!) [PASS]")

    # 4. Honest G1 Warning: unconstrained ambient subspace-tailored triples CAN be negative on sparse C_5 edge pairs!
    rng5 = np.random.default_rng(55)
    idx5 = np.arange(1, 5 ** 4, dtype=np.int64)
    C5 = np.column_stack([(idx5 // (5 ** j)) % 5 for j in range(4)])
    for _ in range(500):
        G5 = np.zeros((4, 10), dtype=np.int64)
        G5[:, :4] = np.eye(4, dtype=np.int64)
        G5[:, 4:] = rng5.integers(0, 5, size=(4, 6))
        U5 = (C5 @ G5) % 5
        E5 = U5[np.all((U5 == 0) | (U5 == 1) | (U5 == 4), axis=1)]
        if 12 <= len(E5) <= 36:
            break
    E50 = np.vstack([np.zeros((1, 10), dtype=np.int64), E5])
    PA5 = np.array([E50[i] for i in range(len(E50)) for j in range(len(E50)) if i or j], dtype=np.int64)
    PB5 = np.array([E50[j] for i in range(len(E50)) for j in range(len(E50)) if i or j], dtype=np.int64)
    U5_l, V5_l = [], []
    while len(U5_l) < 2000:
        v = rng5.choice([0, 2, 3], size=(2000, 10))
        u = rng5.integers(0, 5, size=(2000, 10))
        w = (-u - v) % 5
        ok = (np.any(v != 0, axis=1) & np.any((v @ G5.T) % 5 != 0, axis=1)
              & np.any((u == 1) | (u == 4), axis=1) & np.any((u @ G5.T) % 5 != 0, axis=1)
              & np.any((w == 1) | (w == 4), axis=1) & np.any((w @ G5.T) % 5 != 0, axis=1))
        for iok in np.nonzero(ok)[0]:
            U5_l.append(u[iok])
            V5_l.append(v[iok])
            if len(U5_l) >= 2000:
                break
    M5_amb = COS5[((PA5 @ np.array(U5_l).T) + (PB5 @ np.array(V5_l).T)) % 5]
    c5_lp = np.zeros(2001)
    c5_lp[-1] = 1.0
    res5_amb = linprog(c5_lp, A_ub=np.hstack([M5_amb, -np.ones((len(M5_amb), 1))]), b_ub=np.zeros(len(M5_amb)),
                       A_eq=np.array([[1.0] * 2000 + [0.0]]), b_eq=np.array([1.0]),
                       bounds=[(0.0, 1.0)] * 2000 + [(None, None)], method="highs")
    assert res5_amb.success and res5_amb.fun < -0.05
    print(f"  Honest G1 Diagnostic: unconstrained ambient triples on C_5 (10,4) (|E|={len(E5)}, {len(PA5)} pairs) "
          f"yield {res5_amb.fun:+.6f} < 0 -> edge-pair negativity alone is NOT G1-safe without non-edge control! [PASS] ({time.time()-t0:.2f}s)")


def main():
    t_all = time.time()
    part1_h15_4_hub_glue()
    part2_cyclic_14_15()
    part3_shifted_dual_and_anisotropic_collapse()
    part4_equalized_phi3_and_bernoulli_kernel()
    print(f"\nALL GEN 24 PHASE A FOURIER CHECKS PASSED in {time.time()-t_all:.2f}s")


if __name__ == "__main__":
    main()
