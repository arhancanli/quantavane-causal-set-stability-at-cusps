"""Theorem 1: int v^{z-1} K dv = kappa(z) int_0^inf (-G(P)) P^{1-2z} dP for 1 < z < 3/2, where B e^{gamma t} = G(gamma^2) e^{gamma t} in Minkowski space (rho = 1).
G comes from the integral over hyperboloids (Bessel function K1), the moments from Gamma functions, for five kernels. Floating point, tolerance 3e-4.
Control "symbol.py wrong": a kernel that is not normalised; the identity must fail. Exit code 1 if a check or the control does not do what it must."""
import sys, math, numpy as np
C=math.pi/24; s6=math.sqrt(6.); wrong=len(sys.argv)>1
def k1(x):   # trapezoidal rule for int_0^27 exp(-x cosh u) cosh u du; the cut is harmless for x > 1e-9
    u=np.arange(0,321)*.085; w=np.full(321,.085); w[0]/=2; c=np.cosh(u); out=np.empty_like(x)
    for i in range(0,len(x),4000): out[i:i+4000]=np.exp(-np.outer(x[i:i+4000],c))@(w*c)
    return out
q,wq=np.polynomial.legendre.leggauss(160); r=(q+1)/2; s=9.5*r**2; ds=9.5*r*wq
lx=np.linspace(math.log(3e-3),math.log(3e4),361); P=np.exp(lx); K1=k1(np.outer(np.sqrt(P),s).ravel()).reshape(361,160)*s**2
def layers(c1,p): return c1*np.polyval(p[::-1],C*s**4)*np.exp(-C*s**4), lambda z:c1*sum(a*math.gamma(z+j) for j,a in enumerate(p))
def gauss(c,p):   # K = c e^{-tau^2/2} (p0 + p1 tau^2 + ...)
    return c*np.polyval(p[::-1],s**2)*np.exp(-s**2/2), lambda z:4*C**z*c*sum(a*2**(2*z-1+j)*math.gamma(2*z+j) for j,a in enumerate(p))
def tail(F,P):    # int_0^inf u e^{-u} F(u,P) du
    y,w=np.polynomial.laguerre.laggauss(60); return np.array([np.sum(w*y*F(y,t)) for t in P])
KER=[('four layers',-4/s6,0,*layers(4/s6,[1,-9,8,-4/3]),None),('five layers',16/(3*s6),0,*layers(-24/s6,[1,-151/9,247/9,-32/3,28/27]),None),
     ('six layers, stable',-15/(4*s6),0,*layers(4/s6,[1,-97/8,323/16,-538/48,464/192,-160/960]),None),
     ('smooth kernel',-1,0,*gauss(1/(16*math.pi),[48,-72,18,-1]),lambda P:-P*tail(lambda u,t:(u+t/4)/(u+t/2)**2,P)),
     ('light cone term',-2,8,*gauss(-1/(4*math.pi),[24,-12,1]),lambda P:-P*tail(lambda u,t:1/(u+t/2),P))]
if wrong: KER=[('control',-4/s6,0,*layers(4/s6,[1,-9,8.2,-4/3]),None)]
ok=True
for name,a,lc,K,M,closed in KER:
    G=a+lc/P+4*math.pi/np.sqrt(P)*(K1@(K*ds)); dev=[]
    for z in (9/7,1.2):
        y=-G*P**(2-2*z); I=(y.sum()-(y[0]+y[-1])/2)*(lx[1]-lx[0])+P[0]**(3-2*z)/(3-2*z)-a*P[-1]**(2-2*z)/(2*z-2)
        kap=(2*z-1)*4**(2*z-1)*C**z/(math.pi*math.gamma(2-2*z)**2); dev.append(abs(kap*I-M(z)))
        print("%-19s z=%.4f  moment %9.5f   kappa*int %9.5f"%(name,z,M(z),kap*I))
    j=[i for i in range(360) if G[i]*G[i+1]<0 and P[i]>.01]; z0=[P[i]*(P[i+1]/P[i])**(G[i]/(G[i]-G[i+1])) for i in j]
    print("%-19s G/P at P=0.003: %.3f; changes of sign on P>0 at"%(name,G[0]/P[0]),["%.2f"%t for t in z0]); good=max(dev)<3e-4
    if not wrong: good&=abs(G[0]/P[0]+1)<.05 and ((len(z0)==0)==(name!='five layers'))
    if closed is not None:
        m=(P>.5)&(P<50); d=np.max(np.abs(closed(P[m])-G[m])); print("%-19s largest difference to the closed form for 0.5<P<50: %.1e"%(name,d)); good&=d<1e-3
    ok&=good
if wrong: print("RESULT symbol control: the identity fails, as it must" if not ok else "FAILED: the control passed"); sys.exit(1 if ok else 0)
print("RESULT symbol the identity holds for five kernels; only the five-layer kernel changes sign" if ok else "FAILED"); sys.exit(0 if ok else 1)
