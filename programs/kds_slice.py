# Floating point, two-dimensional finite differences (numpy, scipy). Proposition 5 on the slice u + r = const of Kerr-de Sitter, r_b = 1, r_c = 2, a^2 = 1/2.
# Solves Lap s = K|grad s|, s = 0 at r_b, s = 1 at r_c, for an axisymmetric s, and prints
#   I = (Lambda/4pi) int |grad s| dv,   R = (1/4pi) int |Hess s - |grad s| k|^2/(2|grad s|) dv.
# In vacuum, with level sets that are spheres, (4) is the equality I + R = 1. The number 4 pi is not put into the solution.
# Also: J from the momentum on the level sets, the J-term of Section 10, and the two sides of the bound of Theorem 4.
# Control: the equation with the other sign of k (the expansions at the ends are then not zero), I + R must differ from 1.
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
bad=[]
def check(name,ok):
    print(('ok      ' if ok else 'FAILED  ')+name)
    if not ok: bad.append(name)
rb,rc,a2=1.,2.,.5; a=np.sqrt(a2); P=rb*rc
L=(1-a2/P)/(rb*rb+P+rc*rc+a2); m=.5*(rb*rb+a2)*(1-L*rb*rb)/rb; Xi=1+L*a2; Lam=3*L; J=m*a/Xi**2
Dr=lambda r:(r*r+a2)*(1-L*r*r)-2*m*r
def g4(r,x):                                         # coordinates t = u+r, r, x = cos(theta), phi
    s2=1-x*x; Dt=1+L*a2*x*x; R2=r*r+a2*x*x; z=np.zeros_like(r); o=z+1
    W=[o,-o,z,-a*s2/Xi]; B=[a*o,-a*o,z,-(r*r+a2)/Xi]; dr=[z,o,z,z]; dx=[z,z,o,z]; G=np.empty(r.shape+(4,4))
    for i in range(4):
        for j in range(4): G[...,i,j]=-Dr(r)/R2*W[i]*W[j]-W[i]*dr[j]-W[j]*dr[i]+R2/(Dt*s2)*dx[i]*dx[j]+Dt*s2/R2*B[i]*B[j]
    return G
def adm(r,x):
    G=g4(r,x); h=G[...,1:,1:]; hi=np.linalg.inv(h); bl=G[...,0,1:]; bu=np.einsum('...ij,...j',hi,bl)
    return h,hi,bu,np.sqrt(np.einsum('...i,...i',bl,bu)-G[...,0,0])
def run(nr,nx,sgn=1.):
    dr,dx=(rc-rb)/nr,2./nx; r,x=np.meshgrid(rb+dr*np.arange(nr+1),-1+dx*(np.arange(nx)+.5),indexing='ij')
    h,hi,bu,N=adm(r,x); e=1e-4
    der=lambda f,i:(f(r+e*(i==0),x+e*(i==1))-f(r-e*(i==0),x-e*(i==1)))/(2*e)
    dh=np.zeros(r.shape+(3,3,3)); db=np.zeros(r.shape+(3,3))
    for i in (0,1): dh[...,i,:,:]=der(lambda R,X:adm(R,X)[0],i); db[...,i,:]=der(lambda R,X:adm(R,X)[2],i)
    Lb=np.einsum('...c,...cij->...ij',bu,dh)+np.einsum('...ic,...cj->...ij',db,h)+np.einsum('...jc,...ic->...ij',db,h)
    k=-sgn*Lb/(2*N[...,None,None]); K=np.einsum('...ij,...ij',hi,k)      # k = (d_t h - L_b h)/2N, d_t h = 0
    Gam=.5*np.einsum('...kl,...ijl->...kij',hi,dh+np.einsum('...jil->...ijl',dh)-np.einsum('...lij->...ijl',dh))
    b=-np.einsum('...jk,...ijk->...i',hi,Gam); sq=np.sqrt(np.linalg.det(h))
    grad=lambda s:(np.gradient(s,dr,axis=0,edge_order=2),np.gradient(s,dx,axis=1,edge_order=2))
    s=(r-rb)/(rc-rb)
    for n in range(40):
        sr,sx=grad(s); g0=hi[...,0,0]*sr+hi[...,0,1]*sx; g1=hi[...,1,0]*sr+hi[...,1,1]*sx; lam=np.sqrt(g0*sr+g1*sx)
        br=b[...,0]-K*g0/lam; bx=b[...,1]-K*g1/lam; I,JJ,V=[],[],[]; rhs=np.zeros((nr+1)*nx)
        def ad(p,q,v): I.append(p); JJ.append(q); V.append(v)
        for i in range(nr+1):
            for j in range(nx):
                p=i*nx+j
                if i in (0,nr): ad(p,p,1.); rhs[p]=float(i==nr); continue
                arr,arx,axx=hi[i,j,0,0],hi[i,j,0,1],hi[i,j,1,1]
                for q,c in ((i+1,arr/dr**2+br[i,j]/2/dr),(i-1,arr/dr**2-br[i,j]/2/dr),(i,-2*arr/dr**2)): ad(p,q*nx+j,c)
                if 0<j<nx-1: d1=[(-1,-.5),(1,.5)]; d2=[(-1,1.),(0,-2.),(1,1.)]
                elif j==0: d1=[(0,-1.5),(1,2.),(2,-.5)]; d2=[(0,2.),(1,-5.),(2,4.),(3,-1.)]
                else: d1=[(0,1.5),(-1,-2.),(-2,.5)]; d2=[(0,2.),(-1,-5.),(-2,4.),(-3,-1.)]
                for o,c in d2: ad(p,p+o,axx*c/dx**2)
                for o,c in d1: ad(p,p+o,bx[i,j]*c/dx); ad(p,p+nx+o,arx*c/dx/dr); ad(p,p-nx+o,-arx*c/dx/dr)
        new=sl.spsolve(sp.csr_matrix((V,(I,JJ)),shape=(len(rhs),)*2).tocsc(),rhs).reshape(s.shape); ch=abs(new-s).max(); s=new
        if ch<1e-10: break
    sr,sx=grad(s); ds=np.stack([sr,sx,0*sr],-1); lam=np.sqrt(np.einsum('...ij,...i,...j',hi,ds,ds)); H=np.zeros(r.shape+(3,3))
    srr=np.zeros_like(s); srr[1:-1]=(s[2:]-2*s[1:-1]+s[:-2])/dr**2; srr[0]=2*srr[1]-srr[2]; srr[-1]=2*srr[-2]-srr[-3]
    sxx=np.zeros_like(s); sxx[:,1:-1]=(s[:,2:]-2*s[:,1:-1]+s[:,:-2])/dx**2; sxx[:,0]=2*sxx[:,1]-sxx[:,2]; sxx[:,-1]=2*sxx[:,-2]-sxx[:,-3]
    H[...,0,0]=srr; H[...,1,1]=sxx; H[...,0,1]=H[...,1,0]=np.gradient(sr,dx,axis=1,edge_order=2)
    HH=H-np.einsum('...kij,...k->...ij',Gam,ds)-lam[...,None,None]*k; n2=np.einsum('...ij,...kl,...ik,...jl',HH,HH,hi,hi)
    w=np.ones(nr+1); w[0]=w[-1]=.5; Int=lambda f:2*np.pi*(f*sq*w[:,None]).sum()*dr*dx
    nu=np.einsum('...ij,...j',hi,ds)/lam[...,None]; ke=np.einsum('...i,...i',k[...,2,:],nu)
    return Lam*Int(lam)/(4*np.pi),Int(n2/(2*lam))/(4*np.pi),abs(Int(ke*lam))/(8*np.pi),Int(lam*ke**2/h[...,2,2])/(4*np.pi),ch
err=[]
for nr,nx in ((20,16),(40,32),(80,64)):
    I,R,Jn,Jt,ch=run(nr,nx); err.append(abs(I+R-1)); print('grid %d x %d: I = %.6f, R = %.6f, I+R = %.6f, J = %.6f (exact %.6f), J-term %.6f, last change %.0e'%(nr,nx,I,R,I+R,Jn,J,Jt,ch))
check('I + R tends to 1',err[2]<2e-4 and err[2]<err[0]); check('J from the level sets',abs(Jn-J)<1e-3); check('the J-term is a part of R',0<Jt<R)
I,R,_,_,_=run(40,32,-1.); print('control, other sign of k: I+R = %.4f'%(I+R)); check('control is rejected',abs(I+R-1)>.02)
al=[(q*q+a2)/Xi for q in (rb,rc)]; lhs=4*np.pi*(sum(al)+np.sqrt(al[0]*al[1]))
r,x=np.meshgrid(np.linspace(rb,rc,401),np.linspace(-1,1,401),indexing='ij'); s2=1-x*x
eta2=s2*((1+L*a2*x*x)*(r*r+a2)**2-Dr(r)*a2*s2)/((r*r+a2*x*x)*Xi**2); l=2*np.pi*np.sqrt(eta2.max()); rhs=6*np.pi/Lam*(1+np.sqrt(1-64*np.pi**2*Lam*J*J/l**2))
print('Theorem 4: longest orbit %.3f, 8 pi sqrt(Lambda) J = %.3f, left side %.1f, right side %.1f, 12 pi/Lambda = %.1f'%(l,8*np.pi*np.sqrt(Lam)*J,lhs,rhs,12*np.pi/Lam))
check('Theorem 4 in this example',8*np.pi*np.sqrt(Lam)*J<l and lhs<rhs<12*np.pi/Lam and [round(q,1) for q in (lhs,rhs,12*np.pi/Lam)]==[102.9,119.2,125.7])
print('RESULT '+('ALL CHECKS PASSED' if not bad else 'FAILED: '+'; '.join(bad)))
raise SystemExit(bool(bad))
