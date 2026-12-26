"""Numerical diagnostics only. Solve the bounded-strip Dirichlet problem."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.integrate import quad,simpson
def check(x):
    if not x:raise ArithmeticError('consistency check failed')
def density(t):return 2*(1+t*t)**2*(1-t*t)*np.exp(t*t)
Z=quad(density,-1,1)[0]
g=quad(lambda t:density(t)/(1+t*t),-1,1)[0]/Z
def other(y):
    r=np.sqrt((1-y)*(1+y))
    return 16*np.exp(2/(1+r)-1)/(1+r)**4
check(abs(quad(other,-1,1,epsabs=2e-12,epsrel=2e-12)[0]-Z)<1e-10)
print("Normalization Z_0, g(0)",format(Z,'.12g'),format(g,'.12g'))
def coeff(x):return x/(-np.expm1(-x))

def solve(n,lamb):
    # Solve for the tail 1-F. Angular drift is -lamb, with lamb=1 local.
    # The tilted policy at any constant lamb in (0,1) scales t by a shift.
    t=np.linspace(-6,5,n+1)
    angle=np.pi*(np.arange(n+1)/n)**3
    V=np.zeros((n+1,n+1))
    V[:,0]=1
    V[0,:]=1-angle/np.pi
    V[-1,:]=np.exp(-4*lamb*np.exp(2*t[-1])*angle)
    H=1/(t[1]-t[0])**2
    idx=np.arange((n+1)**2).reshape(V.shape)
    J=idx[1:-1,1:-1].ravel()
    hel,her=np.diff(angle)[:-1],np.diff(angle)[1:]
    lam=4*lamb*np.exp(2*t[1:-1,None])
    # Angular exponential fitting. Each constant-t row alone has
    # exact exponential and constant homogeneous solutions.
    L=lam/np.expm1(np.minimum(700,lam*hel))*2/(hel+her)
    R=coeff(lam*her)*2/(her*(hel+her))
    L,R=L.ravel(),R.ravel()
    top=J-(n+1);bot=J+(n+1)
    row=np.tile(J,5)
    col=np.concatenate((J,top,bot,J-1,J+1))
    data=np.concatenate((L+R+2*H,np.full(len(J)*2,-H),-L,-R))
    mat=sp.csr_matrix((data,(row,col)),shape=(V.size,V.size))[J]
    rhs=-mat@V.ravel()
    V.ravel()[J]=spsolve(mat[:,J],rhs)
    check(np.all(np.isfinite(V)))
    check(V.min()>-1e-8 and V.max()<1+1e-8)
    check(np.diff(V,axis=1).max()<1e-7)
    inner=simpson(V*np.sin(angle),x=angle,axis=1)
    integral=simpson(inner*np.exp(3*t),x=t)
    return V,(16*np.e/Z)*integral

for n in (64,128,224):
    v,c=solve(n,1)
    w,d=solve(n,.5)
    check(np.min(w-v)>-2e-8 and d>c)
    print('Grid',n,'local and half-speed finite-strip integrals',
          format(c,'.9f'),format(d,'.9f'),'ratio',format(d/c,'.6f'))
print('Full-strip ratio from translation',format(2**1.5,'.6f'))
