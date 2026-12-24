"""Rational arithmetic for the paper: conditions (cond) for four, five and six layers, the numbers of Lemma 14, the exponents.
Control "exact.py wrong": the coefficient f3 = 20 is replaced by 21 and one layer coefficient is changed; both blocks must fail. Exit code 1 if something does not do what it must."""
from fractions import Fraction as Q
from math import comb
import sys
bad=len(sys.argv)>1; fails=0
def chk(name,a,b):
    global fails; r=a==b; fails+=not r; print(("ok    " if r else "FAIL  ")+name)
def P(c):    # coefficients in z of M/Gamma = sum_j c_j z(z+1)...(z+j-1)
    out=[Q(0)]*len(c); p=[Q(1)]
    for j,a in enumerate(c):
        for i,x in enumerate(p): out[i]+=a*x
        q=[Q(0)]*(len(p)+1)
        for i,x in enumerate(p): q[i]+=j*x; q[i+1]+=x
        p=q
    return out
val=lambda c,z:sum(a*z**i for i,a in enumerate(P(c))); der=lambda c,z:sum(i*a*z**(i-1) for i,a in enumerate(P(c)) if i)
# units: c1, c0 in multiples of 4/sqrt 6; (cond) reads c1 P'(3/2) = -2/3, c0 = -3 c1 P'(1)
K={'four layers':(Q(1),Q(-1),[Q(1),Q(-9),Q(8),Q(-4,3)]),'five layers':(Q(-6),Q(4,3),[Q(1),Q(-151,9),Q(247,9),Q(-32,3),Q(28,27)]),
   'six layers':(Q(1),Q(-15,16),[Q(1),Q(-97,8),Q(323,16),Q(-538,48),Q(464,192),Q(-160,960)])}
if bad: K['five layers'][2][4]=Q(29,27)
for n,(c1,c0,c) in K.items():
    chk(n+": zeros at 1/2, 1, 3/2",[val(c,Q(k,2)) for k in (1,2,3)],[0,0,0]); chk(n+": normalisation",(c1*der(c,Q(3,2)),-3*c1*der(c,Q(1))),(Q(-2,3),c0))
chk("P4(9/7) = 22/343, P5(9/7) = 0, six layers: 22/343 (1-27/784)",[val(K[n][2],Q(9,7)) for n in K],[Q(22,343),0,Q(22,343)*(1-Q(27,784))])
chk("five layers: P5 = P4 (1-7z/9)",P(K['five layers'][2]),[a-Q(7,9)*b for a,b in zip(P(K['four layers'][2])+[0],[0]+P(K['four layers'][2]))])
def ser(a,p,m):   # coefficient m of (1+a1 x+...)^p
    h=[Q(1)]
    for k in range(1,m+1): h.append(sum((p*j-(k-j))*(a[j] if j<len(a) else 0)*h[k-j] for j in range(1,k+1))/k)
    return h[m]
f=[0,0]+[Q(comb(6,k)) for k in range(2,7)]
if bad: f[3]+=1
def q35(ph): a=[Q(1)]+[f[k]/ph for k in range(3,7)]; return ser(a,Q(-3,2),2)/3,ser(a,Q(-5,2),4)/5
rhs=lambda ph:Q(1,2)/ph-Q(2805,8)/ph**2+19875/ph**3-226250/ph**4
chk("q3^2-q5 at five points",[q35(Q(p))[0]**2-q35(Q(p))[1] for p in (12,13,17,20,31)],[rhs(Q(p)) for p in (12,13,17,20,31)])
X=Q(1,2)*4-Q(2805,8)*Q(4,5)/12+19875*Q(4,9)/144-226250*Q(4,13)/1728
chk("edge integral -112/351",X,Q(-112,351)); chk("tie: q3 = 10/9, factor of A' = 5/4",(q35(Q(12))[0],3*f[3]/48),(Q(10,9),Q(5,4)))
chk("alpha: 35/72 - (5/8)(112/351) = 805/2808",(2*Q(10,9)-Q(5,4))/2+Q(5,8)*X,Q(805,2808))
chk("weights: 9/7, 3/2-9/7 = 3/14, 9/7+11/42 = 65/42 > 3/2, sextic 15/10 = 3/2",(Q(4+2+3,7),Q(3,2)-Q(9,7),Q(9,7)+Q(11,42),Q(6+5+4,10)),(Q(9,7),Q(3,14),Q(65,42),Q(3,2)))
if bad: print("RESULT exact control: identities fail, as they must" if fails>=3 else "FAILED: the control passed"); sys.exit(0 if fails>=3 else 1)
print("RESULT exact all identities hold" if not fails else "FAILED"); sys.exit(1 if fails else 0)
