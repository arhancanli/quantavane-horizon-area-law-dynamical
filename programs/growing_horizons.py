# Two future horizons that grow (Sections 11 to 13 of the paper): explicit terms. Standard library only.
# Parts 1 and 2 use exact rational arithmetic, parts 3 and 4 floating point (classical Runge-Kutta steps).
# Part 1: boundary term in Schwarzschild-de Sitter spacetime with the inner end at r0 > r_b, formula (16); the collar r = r_b + kappa U V.
# Part 2: radial light rays that cross dust flowing out, formula (22).
# Part 3: light rays from near the hole through infalling dust to the cosmological horizon, Proposition 17, formula (21): both sides, and the size of the wrong term.
# Part 4: one region with infalling dust at the hole and dust flowing out at the cosmological horizon: both horizons grow; areas of all sections.
import math
from fractions import Fraction as Q
bad=[]
def check(name,ok):
    print(('ok      ' if ok else 'FAILED  ')+name)
    if not ok: bad.append(name)

# ---- Part 1 ----  Lambda/3 = 1/91^2, r_b = 11, r_c = 85, 11^2 + 11*85 + 85^2 = 91^2
L=Q(1,91**2); rb,rc=Q(11),Q(85); m=L*rb*rc*(rb+rc)/2
f=lambda r:1-2*m/r-L*r*r
check('1 the two radii are horizons of the same mass',f(rb)==0==f(rc))
R0=[Q(12),Q(15),Q(30),Q(60),Q(111,10)]
left=lambda r0,r1:L*(r0*r0+r0*r1+r1*r1)
check('1 formula (16), exact, five inner radii',all(left(r,rc)==1+r*f(r)/(rc-r) for r in R0))
check('1 control: with the opposite sign or half of the term it is wrong',all(left(r,rc)!=1-r*f(r)/(rc-r) and left(r,rc)!=1+r*f(r)/(2*(rc-r)) for r in R0))
ex=[(left(rb+Q(1,10**k),rc)-1)*10**k for k in (2,4,6)]
check('1 the term is positive and vanishes in proportion to r0 - r_b',min(ex)>0 and abs(ex[2]/ex[1]-1)<Q(1,10**4))
ka=(2*m/rb**2-2*L*rb)/2                                   # surface gravity f'(r_b)/2
al=lambda U,V:2*U/V-f(rb+ka*U*V)/(ka*V)**2                # component dV^2 for r = r_b + kappa U V, V = exp(kappa v)/kappa
f2=-4*m/rb**3-2*L                                         # f''(r_b)
UV=[(Q(2),Q(1,10**k)) for k in (3,5,7)]+[(Q(1,10**k),Q(3)) for k in (3,5,7)]
check('1 collar: alpha = U^2 alphahat, alphahat -> -f"(r_b)/2 for U V -> 0',all(abs(al(U,V)/U**2+f2/2)<U*V for U,V in UV))
check('1 collar: alphahat depends on U V only',al(Q(2),Q(1,50))/4==al(Q(1,25),Q(1))*625)
check('1 control: with kappa/2 in the place of kappa alpha is not O(U^2)',abs((2*Q(1,10**5)-f(rb+ka*Q(1,10**5)/2)/(ka/2)**2)/Q(1,10**10))>10**3)

# ---- Part 2 ----
ok=ctl=True
for mu in (Q(10),Q(14),Q(17)):
    g=lambda r:1-2*mu/r-L*r*r
    for r0,r1 in ((Q(20),Q(80)),(Q(25),Q(84)),(Q(33),Q(88))):
        ok&=left(r0,r1)==1+r0*g(r0)/(r1-r0)-r1*g(r1)/(r1-r0); ctl&=left(r0,r1)!=1+r0*g(r0)/(r1-r0)+r1*g(r1)/(r1-r0)
check('2 formula (22), exact',ok); check('2 control: with the other sign at the outer end it is wrong',ctl)

# ---- Part 3 ---- Lambda = 3, mass of the hole .05 -> .12 for 0 < v < 3
def step(x): x=min(1.,max(0.,x)); return x**4*(35-84*x+70*x*x-20*x**3)
m1,mf,m3=.05,.12,.16
def roots(mu):                                             # the two positive zeros of r - 2 mu - r^3
    h=lambda r:r-2*mu-r**3
    def bis(a,b):
        for _ in range(200):
            c=(a+b)/2
            if (h(a)>0)==(h(c)>0): a=c
            else: b=c
        return (a+b)/2
    s=1/math.sqrt(3); return bis(1e-9,s),bis(s,1.)
mv=lambda v:m1+(mf-m1)*step(v/3)
F=lambda mu,r:1-2*mu/r-r*r
def rk(rhs,x,y,x1,h):
    n=max(1,int(round(abs(x1-x)/h))); h=(x1-x)/n
    for i in range(n):
        a=rhs(x,y); b=rhs(x+h/2,[p+h/2*q for p,q in zip(y,a)]); c=rhs(x+h/2,[p+h/2*q for p,q in zip(y,b)]); d=rhs(x+h,[p+h*q for p,q in zip(y,c)])
        y=[p+h/6*(q+2*s+2*t+w) for p,q,s,t,w in zip(y,a,b,c,d)]; x+=h
    return y
RB,RC=roots(mf); kb=mf/RB**2-RB
def ray(v0,T,h=.004):                                      # ray through r = .5 at v = T >= 3; y = (r, log k^v, s, int r^2 ds)
    rhs=lambda v,y:[F(mv(v),y[0])/2,-(mv(v)/y[0]**2-y[0]),math.exp(-y[1]),y[0]**2*math.exp(-y[1])]
    r0,lk,s,I=rk(rhs,T,[.5,0.,0.,0.],v0,h); kr=F(mf,.5)/2  # after T the mass is constant and r is affine
    S=-s+(RC-.5)/kr; J=-I+(RC**3-.125)/(3*kr)
    return r0,r0*r0+r0*RC+RC*RC,3*J/S,2*r0*math.exp(-lk)/S
print('   v0   T    r0        r0^2+r0 r_c+r_c^2   Lambda int r^2 ds   1 + boundary term   term      term*exp(kappa(T-v0))')
rows=[]
for v0,T in ((4.,5.),(4.,9.),(4.,12.),(1.,5.),(1.,9.),(1.,12.)):
    r0,a,b,w=ray(v0,T); rows.append((v0,T,a,b,w)); print('  %3.0f %4.0f  %.6f  %.9f       %.9f         %.9f         %.2e  %.4f'%(v0,T,r0,a,b,1+w,w,w*math.exp(kb*(T-v0))))
check('3 formula (21): the second inequality is an equality for this dust',max(abs(b-1-w) for _,_,a,b,w in rows)<1e-8)
check('3 the first inequality; strict if the ray crosses dust, equality if not',all(a<b-1e-3 if v0<3 else abs(a-b)<1e-8 for v0,T,a,b,w in rows))
check('3 the wrong term falls like exp(-kappa (T - v0)), also while the hole grows',all(.2<w*math.exp(kb*(T-v0))<2 for v0,T,a,b,w in rows))
check('3 control: without the boundary term the identity is wrong at T = 5, and the left side of (A) can be above the bound',all(abs(b-1)>1e-3 for v0,T,a,b,w in rows if T==5) and rows[0][2]>1.1)

# ---- Part 4 ---- hole: .05 -> .12 for 0 < v < 3; cosmological side: .16 -> .12 for 0 < u < 3
mu=lambda u:m3+(mf-m3)*step(u/3)
Hb=[(3.,RB)]; Hc=[(3.,RC)]
while Hb[-1][0]>-4:
    x,r=Hb[-1]; Hb.append((x-.25,rk(lambda v,y:[F(mv(v),y[0])/2],x,[r],x-.25,.005)[0]))
    x,r=Hc[-1]; Hc.append((x-.25,rk(lambda u,y:[-F(mu(u),y[0])/2],x,[r],x-.25,.005)[0]))
check('4 both horizons grow',all(a[1]>b[1] for H in (Hb,Hc) for a,b in zip(H,H[1:])))
check('4 the event horizons lie outside the zeros of f during the growth',all(r>roots(mv(v))[0] for v,r in Hb[1:]) and all(r>roots(mu(u))[1] for u,r in Hc[1:]))
X=lambda a,b:a*a+a*b+b*b
check('4 final areas: equality in (A)',abs(X(RB,RC)-1)<1e-12)
check('4 all other pairs of sections: strict inequality',all(X(a,b)<1-1e-9 for i,(_,a) in enumerate(Hb) for j,(_,b) in enumerate(Hc) if i+j>0))
E=[(u,X(roots(mu(u))[0],r)-1,-r*F(mu(u),r)/(r-roots(mu(u))[0])) for u,r in Hc[1:]]
check('4 excess for r0 = r_b(m(u)) agrees with (22)',max(abs(a-b) for _,a,b in E)<1e-9)
top=max(E,key=lambda e:e[1]); print('   largest excess for r0 = r_b(m(u)): %.4f at u = %.2f'%(top[1],top[0]))
check('4 control: with this r0 the bound is exceeded during the growth',top[1]>.01)
print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT %d CHECKS FAILED'%len(bad))
