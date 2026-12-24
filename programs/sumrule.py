"""Theorem 1 in high precision: moment(z) = kappa(z) int_0^inf (-G(P)) P^{1-2z} dP for z = 9/7, 1.15, 1.4 and five kernels (rho = 1).
G from the integral over hyperboloids (Bessel K1) by the trapezoidal rule in ln s (step 1/128) and ln P (step 1/64); all arguments sqrt(P) s lie on one grid.
The moments come from Gamma functions and are never used in G. Ball arithmetic is used for rounding only; the quadrature errors are estimated, not enclosed:
aliasing in ln s below e^{-150} before a loss of e^{63}, tails in ln P (outside of [-40,25]) summed as geometric series of the leading terms -G = P and -G = -a, relative error e^{-40}.
TOLERANCE 1e-14, written on 24 Dec 2026, 13:25, BEFORE the first run.
Control inside: a kernel with one wrong coefficient must miss the identity by more than 1e-3. Exit code 1 if a check or the control does not do what it must."""
import sys
import time; T0=time.time()
from flint import arb, arb_poly, fmpq, ctx
ctx.prec=400
A=arb; pi=A.pi(); C=pi/24; h=A(1)/128
L,U=62*128,3*128               # ln s from -62 to 3
W0,W1=-40*64,25*64             # ln P from -40 to 25, step 2h = 1/64
S=[(h*j).exp() for j in range(-L,U+1)]
lo=W0-L; X=[(h*k).exp() for k in range(lo,W1+U+1)]
def K1(x):
    return x.bessel_k(A(1)) if x<A(900) else A(0)
K=[K1(x) for x in X]
def symbol(c0,ker):            # ker(s) = kernel as a function of proper time s at rho=1 (includes c1)
    F=[s**3*ker(s) for s in S]                         # s^2 ds = s^3 dln s
    P=arb_poly(K)*arb_poly(F[::-1]); n=len(F); g=[]
    for i in range(W1-W0+1): g.append(c0+4*pi*h*P[n-1+i]*(-(h*(W0+i))).exp())
    return g
def kappa(z): return (2*z-1)*A(4)**(2*z-1)*C**z/(pi*(2-2*z).gamma()**2)
def rhs(g,c0,z):
    t=2-2*z; w=[-g[i]*(t*2*h*(W0+i)).exp() for i in range(len(g))]
    H=2*h; e1,e2=(1+t)*H,-t*H                          # both positive
    low=((1+t)*H*W0).exp()/(e1.exp()-1); up=-c0*(t*H*W1).exp()/(e2.exp()-1)   # sum over the grid points left and right of the window
    return kappa(z)*H*(sum(w,A(0))+low+up)
def poly(p,u):
    r=A(0)
    for c in p[::-1]: r=r*u+c
    return r
s6=A(6).sqrt(); q=lambda a,b=1:A(a)/A(b)
def layers(c1,p): return (lambda s:c1*poly(p,C*s**4)*(-C*s**4).exp()), (lambda z:c1*sum((p[j]*(z+j).gamma() for j in range(len(p))),A(0)))
# smooth kernel f=(p0+p1 s+p2 s^2+p3 s^3) exp(-s^2): M(z)=1/2 sum p_j Gamma((z+j)/2); p from M(1/2)=M(1)=M(3/2)=0, then c1,c0 from the flat limit
from flint import arb_mat
m=lambda z,j:((z+j)/2).gamma()/2
zs=[q(1,2),q(1),q(3,2)]
sol=arb_mat([[m(z,j) for j in (1,2,3)] for z in zs]).solve(arb_mat([[-m(z,0)] for z in zs]))
ps=[A(1)]+[sol[j,0] for j in range(3)]
dM=lambda z:sum((ps[j]*m(z,j)*((z+j)/2).digamma()/2 for j in range(4)),A(0))
c1s=-q(4,3)*(pi/6).sqrt()/dM(q(3,2)); c0s=-3*c1s*dM(q(1))
f4=[q(1),q(-9),q(8),q(-4,3)]; f5=[q(1),q(-151,9),q(247,9),q(-32,3),q(28,27)]
f6=[q(1),q(-97,8),q(323,16),q(-538,48),q(464,192),q(-160,960)]
bad=[q(1),q(-9),q(8),q(-5,4)]
cases=[('four layers',-4/s6)+layers(4/s6,f4),('five layers f5',q(16,3)/s6)+layers(-24/s6,f5),('six layers, stable',-15/(4*s6))+layers(4/s6,f6),
 ('smooth, exp(-s^2)',c0s,lambda s:c1s*poly(ps,C*s**4)*(-(C*s**4)**2).exp(),lambda z:c1s*sum((ps[j]*m(z,j) for j in range(4)),A(0))),
 ('exp(-tau^2/2), closed form',A(-1),lambda s:(48-72*s**2+18*s**4-s**6)*(-s**2/2).exp()/(16*pi),
   lambda z:4*C**z*(-1/(16*pi))*A(2)**(2*z-1)*(2*z).gamma()*(4*z-2)*(4*z-4)*(4*z-6)),
 ('CONTROL one coefficient wrong',-4/s6)+layers(4/s6,bad)]
fl=lambda x:float(x.mid())
ok=True
for name,c0,ker,M in cases:
    g=symbol(c0,ker); d=[]
    for z in (q(9,7),q(23,20),q(7,5)):
        l,r=M(z),rhs(g,c0,z); d.append(abs(fl(l-r))); 
        if z.overlaps(q(9,7)): v=(fl(l),fl(r))
    ch=[i for i in range(1,len(g)) if fl(g[i-1])*fl(g[i])<0]
    ctl=name.startswith('CONTROL'); ok&=(min(d)>1e-3 if ctl else max(d)<1e-14)
    print('%-30s c1M(9/7)=%.15f rhs=%.15f max|diff| over z=9/7,1.15,1.4: %.1e  c0=%.5f g/Z at 0: %.12f sign changes near Z=%s'%(name,v[0],v[1],max(d),fl(c0),fl(g[0])/fl((2*h*W0).exp()),[round(fl((2*h*(W0+i)).exp()),3) for i in ch]))
# zero of the five layer symbol by bisection on the direct integral
def g1(Z,c0,ker): r=Z.sqrt(); return c0+4*pi/r*4*h*sum((S[j]**3*K1(r*S[j])*ker(S[j]) for j in range(L-20*128,L+U+1,4)),A(0))   # step 1/32, ln s from -20
a,b=A(1),A(2)
for _ in range(45):
    c=(a+b)/2
    if g1(c,cases[1][1],cases[1][2]).mid()<0: a=c
    else: b=c
print('five layers: Z0=%.12f rate Z0^(1/2)=%.12f'%(fl(a),fl(a.sqrt())),' kappa(9/7)=%.12f'%fl(kappa(q(9,7))))
print('%.1f s'%(time.time()-T0)); print('RESULT sumrule the identity holds for five kernels within 1e-14, the control fails' if ok else 'FAILED'); sys.exit(0 if ok else 1)
