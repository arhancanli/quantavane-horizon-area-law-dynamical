# Exact rational arithmetic, no floating point in the checks.
# A: Kerr-de Sitter relations of Section 7 (metric, temporal function, horizons, relation between the areas and J, mass formula, the example).
# B: the dust example of Section 8 (roots, areas, slices).   C: boundary terms of Proposition 5.   D: the integral of a squared linear function.
# Each part has a control: a wrong formula that has to be rejected.
from fractions import Fraction as Q
import random
random.seed(8); bad=[]
def check(name,ok):
    print(('ok      ' if ok else 'FAILED  ')+name)
    if not ok: bad.append(name)
rnd=lambda lo,hi: Q(random.randint(1,999),1000)*(hi-lo)+lo
def inv(M):
    n=len(M); A=[list(r)+[Q(i==j) for j in range(n)] for i,r in enumerate(M)]
    for c in range(n):
        p=next(i for i in range(c,n) if A[i][c]!=0); A[c],A[p]=A[p],A[c]; d=A[c][c]; A[c]=[x/d for x in A[c]]
        for i in range(n):
            if i!=c and A[i][c]!=0: k=A[i][c]; A[i]=[x-k*y for x,y in zip(A[i],A[c])]
    return [r[n:] for r in A]
class KdS:
    def __init__(s,rb,rc,a):
        P=rb*rc; s.a,s.rb,s.rc=a,rb,rc; s.L=(1-a*a/P)/(rb*rb+P+rc*rc+a*a); s.Xi=1+s.L*a*a
        s.m=(rb*rb+a*a)*(1-s.L*rb*rb)/(2*rb); s.al=[(r*r+a*a)/s.Xi for r in (rb,rc)]; s.J2=(s.m*a)**2/s.Xi**4
    def D(s,r): return (r*r+s.a**2)*(1-s.L*r*r)-2*s.m*r
    def dD(s,r): return 2*r*(1-s.L*r*r)-2*s.L*r*(r*r+s.a**2)-2*s.m
    def XY(s): return (1-s.L*(s.al[0]+s.al[1]))**2-s.L**2*s.al[0]*s.al[1]
    def metric(s,r,x):                       # coordinates u, r, x = cos(theta), phi
        a=s.a; s2=1-x*x; R=r*r+a*a*x*x; Dt=1+s.L*a*a*x*x
        W=[Q(1),Q(0),Q(0),-a*s2/s.Xi]; B=[a,Q(0),Q(0),-(r*r+a*a)/s.Xi]; dr=[Q(0),Q(1),Q(0),Q(0)]; dx=[Q(0),Q(0),Q(1),Q(0)]
        return [[-s.D(r)/R*W[i]*W[j]-W[i]*dr[j]-W[j]*dr[i]+R/(Dt*s2)*dx[i]*dx[j]+Dt*s2/R*B[i]*B[j] for j in range(4)] for i in range(4)]
ok=dict.fromkeys(['roots','rel','mass','norm','neg','null','kap','ctl'],True); n=0
while n<200:
    rb=rnd(Q(1,2),Q(2)); rc=rb+rnd(Q(1,10),Q(3)); a=rnd(Q(1,20),Q(1))
    if a*a>=rb*rc: continue
    k=KdS(rb,rc,a)
    if k.m<=0 or k.dD(rb)<0: continue        # r_b, r_c have to be the two largest zeros
    n+=1; L=k.L
    ok['roots']&= k.D(rb)==0==k.D(rc)
    ok['rel']  &= k.XY()==4*k.J2/(k.al[0]*k.al[1]) and k.XY()>0 and 1-L*sum(k.al)>0
    ok['mass'] &= all((k.m/k.Xi**2)**2==al*(1-L*al)**2/4+k.J2*(1-L*al)/al for al in k.al)
    ok['ctl']  &= k.XY()!=2*k.J2/(k.al[0]*k.al[1])
    r=rb+(rc-rb)*Q(random.randint(0,4),4); x=Q(random.randint(-9,9),10); g=k.metric(r,x); gi=inv(g); R=r*r+a*a*x*x
    nn=R*(gi[0][0]+2*gi[0][1]+gi[1][1]); f=k.D(r)-2*(r*r+a*a)+a*a*(1-x*x)/(1+L*a*a*x*x)
    ok['norm']&= nn==f; ok['neg']&= f<=-r*r-L*r*r*(r*r+a*a)-2*k.m*r<0
    for q in (rb,rc):
        h=k.metric(q,x); Om=a*k.Xi/(q*q+a*a); l=[Q(1),Q(0),Q(0),Om]; ok['null']&= all(sum(h[i][j]*l[j] for j in range(4))==0 for i in (0,2,3)) and h[1][1]==0
    ok['kap']&= k.dD(rb)>=0>=k.dD(rc)
check('A Kerr-de Sitter: r_b, r_c are zeros of Delta_r (200 cases)',ok['roots'])
check('A relation (14): X Y = 64 pi^2 J^2/(A_b A_c), and X, Y > 0',ok['rel'])
check('A mass formula at both horizons',ok['mass'])
check('A norm of d(u+r) from the inverse metric, and its negative upper bound',ok['norm'] and ok['neg'])
check('A generators d_u + Omega_i d_phi are null and normal on both horizons; the lines in r are null',ok['null'])
check('A signs of the surface gravities',ok['kap'])
check('A control: the relation with half of J^2 is rejected in all cases',ok['ctl'])
XY=lambda rb,rc,a2:(lambda L:(lambda X,al,be:(1-L*(al+be))**2-L*L*al*be)(0,(rb*rb+a2)/(1+L*a2),(rc*rc+a2)/(1+L*a2)))((1-a2/(rb*rc))/(rb*rb+rb*rc+rc*rc+a2))
check('A example r_b=1, r_c=2, a^2=1/2: X Y = 6/49',XY(Q(1),Q(2),Q(1,2))==Q(6,49))
# Delta_r - a^2 = r(-r^3/10+19r/20-27/20); the maximum of 19r/20-r^3/10 is (2/3)(19/20)sqrt(19/6)
D=lambda r:(r*r+Q(1,2))*(1-r*r/10)-Q(27,20)*r
check('A example: Delta_r < a^2 on [1,2], so d_u is spacelike on the whole equator',D(Q(1))==0==D(Q(2)) and all(D(r)-Q(1,2)==r*(-r**3/10+Q(19,20)*r-Q(27,20)) for r in (Q(1),Q(5,4),Q(3,2),Q(7,4),Q(2))) and (Q(19,30))**2*Q(19,6)<Q(27,20)**2)
N=91; L=Q(1,N*N); pairs=[(11,85),(19,80)]; ms=[Q(b*c*(b+c),2*N*N) for b,c in pairs]
check('B r^2+rs+s^2 = 91^2 and zeros of f for both masses',all(b*b+b*c+c*c==N*N and all(1-2*m/r-L*r*r==0 for r in (b,c)) for (b,c),m in zip(pairs,ms)))
check('B m_1 < m_2 < 1/sqrt(27 L)',ms[0]<ms[1] and 27*L*ms[1]**2<1)
val=L*(11*11+11*80+80*80); check('B early hole and late cosmological horizon: 7401/8281 < 1',val==Q(7401,8281) and val<1)
check('B control: late cosmological radius replaced by the early one gives 1, not a strict inequality',not L*(11*11+11*85+85*85)<1)
t=True
for _ in range(100):
    A,F,tp=rnd(Q(1,5),Q(3)),rnd(Q(0),Q(2)),rnd(Q(1,5),Q(4)); gi=inv([[-F,-A],[-A,Q(0)]]); t&= gi[0][0]*tp*tp+2*gi[0][1]*tp+gi[1][1]==(F-2*A*tp)/A**2
check('B norm of dt for t = tau(u)+r',t)
t=c=True
for _ in range(200):
    P=[[Q(0)]*3 for _ in range(3)]
    for i in range(3):
        for j in range(i,3): P[i][j]=P[j][i]=rnd(Q(-2),Q(2))
    H,sN=rnd(Q(-2),Q(2)),rnd(Q(-2),Q(2))
    if sN==0 or H==0: continue
    tr=P[0][0]+P[1][1]+P[2][2]; trS=P[0][0]+P[1][1]; sNN=tr*abs(sN)-sN*H          # equation at a boundary, N = third direction, H = div N
    flux=sN*(sNN/abs(sN)-P[2][2]); th=lambda e:trS+e*H
    t&= flux==(abs(sN)*th(-1) if sN>0 else -abs(sN)*th(1)); c&= flux!=(abs(sN)*th(1) if sN>0 else -abs(sN)*th(-1))
check('C boundary flux |s_N| theta(n-N) or -|s_N| theta(n+N)',t); check('C control: the two expansions exchanged are rejected',c)
p,q=Q(3,7),Q(5,4); check('D int_0^1 ((1-s)p+sq)^2 ds = (p^2+pq+q^2)/3',p*p+p*(q-p)+(q-p)**2/3==(p*p+p*q+q*q)/3)
print('RESULT '+('ALL CHECKS PASSED' if not bad else 'FAILED: '+'; '.join(bad)))
raise SystemExit(bool(bad))
