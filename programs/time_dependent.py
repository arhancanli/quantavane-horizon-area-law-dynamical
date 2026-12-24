# Floating point, standard library only.
# Part 1: formula (9) of the paper in the spherically symmetric metric  -F du^2 - 2A du dr + u G dr^2 + r^2 dOmega^2, where F, A, G depend on u and r.
#   u = 0 is a null hypersurface with rays along d_r, X = d_u, (L_X g)(d_r,d_r) = G. On the spacelike surface u = -eta v(r) both sides of
#   eta (Lap phi - K |grad phi|) = phi_ss/e + O(eta),  e = 2 v_s E - v (L_X g)(k,k)  are computed; the left side directly from the metric.
#   Extrapolation from eta and eta/2 removes the O(eta) term. Control: with e without the term L_X g the extrapolated value is wrong.
# Part 2: the light rays of the dust example (Section 8): Lambda/3 = 1/91^2, r_b = 11 -> 19, r_c = 85 -> 80.
import cmath, math
bad=[]
def check(name,ok):
    print(('ok      ' if ok else 'FAILED  ')+name)
    if not ok: bad.append(name)
h=1e-30
d=lambda f,x: f(x+1j*h).imag/h                       # derivative of a real analytic function by a complex step
F=lambda u,r: .4+.2*cmath.sin(r+u); A=lambda u,r: 1.1+.3*cmath.cos(.7*r)+.2*u*r
def left(eta,r0,G,v,dv,dphi):
    U=lambda r:-eta*v(r); dU=lambda r:-eta*dv(r); grr=lambda u,r:u*G(u,r)
    det=lambda u,r:-F(u,r)*grr(u,r)-A(u,r)**2
    def up(u,r):                                      # n^a sqrt|g| r^2, n = future unit normal of the surfaces u-U(r) = const
        D=det(u,r); guu,gur,gr=grr(u,r)/D,A(u,r)/D,-F(u,r)/D; w=(1,-dU(r)); q=guu*w[0]**2+2*gur*w[0]*w[1]+gr*w[1]**2
        N=1/cmath.sqrt(-q); vol=cmath.sqrt(-D)*r*r
        return -N*(guu*w[0]+gur*w[1])*vol,-N*(gur*w[0]+gr*w[1])*vol,vol
    u0=U(r0).real if isinstance(U(r0),complex) else U(r0)
    K=(d(lambda u:up(u,r0)[0],u0)+d(lambda r:up(u0,r)[1],r0))/up(u0,r0)[2].real
    hh=lambda r:-F(U(r),r)*dU(r)**2-2*A(U(r),r)*dU(r)+grr(U(r),r)
    H=hh(r0+0j).real; assert H>0,'not spacelike'
    lap=d(lambda r:r*r*dphi(r)/cmath.sqrt(hh(r)),r0)/(math.sqrt(H)*r0*r0)
    return eta*(lap-K*abs(dphi(r0+0j))/math.sqrt(H))
worst=0; ctl=9; rate=[]; first=0
for r0 in (1.,1.4,2.1):
    for g in (.8,-.9):
        G=lambda u,r:g*(1+.3*r+u); v=lambda r:cmath.exp(.9*r); dv=lambda r:.9*cmath.exp(.9*r); dphi=lambda r:1+.5*r+.2*cmath.sin(r)
        A0=A(0,r0).real; G0=G(0,r0); Gam=(d(lambda r:A(0,r),r0)+G0/2)/A0
        num=d(dphi,r0)-dphi(r0+0j).real*Gam; e=2*A0*dv(r0).real-v(r0).real*G0; e0=2*A0*dv(r0).real
        assert e>0
        va=[left(eta,r0,G,v,dv,dphi) for eta in (1e-3,5e-4,2.5e-4)]; er=[abs(q-num/e) for q in va]; ex=2*va[2]-va[1]
        first=max(first,er[2]); worst=max(worst,abs(ex-num/e)); rate+=[er[0]/er[1],er[1]/er[2]]; ctl=min(ctl,abs(ex-num/e0))
print('part 1: largest difference at eta = 2.5e-4: %.2e; ratios for eta -> eta/2 between %.3f and %.3f; after extrapolation %.1e; control at least %.1e'%(first,min(rate),max(rate),worst,ctl))
check('1 formula (9), error of first order in eta',first<2e-3 and worst<1e-5 and min(rate)>1.8 and max(rate)<2.2)
check('1 control: without the term L_X g the formula is wrong',ctl>100*worst)
L=1/91**2; m1=11*85*96/(2*91**2); m2=19*80*99/(2*91**2); V=60.
def m(v): x=min(max(v/V,0.),1.); return m1+(m2-m1)*x**3*(10-15*x+6*x*x)
f=lambda v,r:1-2*m(v)/r-L*r*r
def ray(r,v,dv,n):
    lo=1e9; mono=True
    for _ in range(n):
        k1=f(v,r)/2; k2=f(v+dv/2,r+dv/2*k1)/2; k3=f(v+dv/2,r+dv/2*k2)/2; k4=f(v+dv,r+dv*k3)/2
        q=r+dv*(k1+2*k2+2*k3+k4)/6; lo=min(lo,k1*2); mono&=(q-r)*dv>=-1e-13; r=q; v+=dv
    return r,lo,mono
ok=True
for r2 in (19.01,20.,35.,60.,79.,79.99):
    a,l1,o1=ray(r2,V,-.5,2200); b,l2,o2=ray(r2,V,.5,8000); x=ray(r2,V,-.5,120)[0]
    print('part 2: r(v_2) = %5.2f, r(v_1) = %7.4f, limits %.6f and %.6f'%(r2,x,a,b)); ok&= abs(a-11)<1e-5 and abs(b-80)<1e-5 and o1 and o2 and min(l1,l2)>-1e-12 and 11<x<80
check('2 the rays run from r_b(m_1) = 11 to r_c(m_2) = 80 with r increasing',ok)
x=ray(18.9,V,.5,200)[0]; y=ray(80.5,V,.5,400)[0]
check('2 control: rays that start outside the interval at v_2 do not reach r = 80 from below',0<x<18.5 and y>80)
print('RESULT '+('ALL CHECKS PASSED' if not bad else 'FAILED: '+'; '.join(bad)))
raise SystemExit(bool(bad))
