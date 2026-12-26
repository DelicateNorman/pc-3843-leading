"""Local algebra, change of variables and sign tests for PC-3843."""
import sympy as s
def check(condition):
    if not condition:raise ArithmeticError("identity failed")
def eq(x,y=0):
    check(s.simplify(x-y)==0)

r,k,z,x,y=s.symbols("r k z x y",real=True)
a,b=s.symbols("a b",positive=True)
alpha=(1+k)/(1+2*k)
beta=(1+k)/2
D=((1+r)**2+2*k*(1-r**2))/4
eq(beta/D.subs(r,0),2*alpha)
eq(1/(2*D.subs(r,0)*(2*alpha+1)),2/(3+4*k))
A=r**2*D
B=r**2*(1+z)**2/4+k*(1-r*r)*z*z/2
eq(A-B,(r-z)*(r*r*(2+r+z)/2+k*(1-r*r)*(r+z))/2)
rho=s.symbols("rho")
J=s.cancel(( (r-z)/2-rho*(A-B))/(r-z))
C=s.limit(J.subs({z:r*b,rho:2/((3+4*k)*r)}),r,0)
eq(C,s.Rational(1,2)-k*(1+b)/(3+4*k))
check(C.subs({k:1,b:1})!=s.Rational(1,2))
print("Endpoint powers and limiting objective verified")

# Directly multiply all measurement columns, project onto (x,z)
# and take the strong-drive scaling limit on both sheets of the sphere.
S=s.Matrix([x,y,z]);E=s.eye(3);ez=E[:,2]
cols=[((1+z)*E[:,i]-S[i]*(S+ez))/s.sqrt(2) for i in (0,1)]
cols.append(s.sqrt(k)*(ez-z*S))
M=s.Matrix.hstack(*cols)
X,Z,w,h=s.symbols("X Z w h",real=True)
for sign in [1,-1]:
    sub={x:h*X,z:h*Z,y:sign*s.sqrt(1-h*h*(X*X+Z*Z))}
    cov=M.extract([0,2],[0,1,2]).subs(sub).subs(h,0)
    check(s.simplify(cov*cov.T/2-s.diag(1,1+2*k)/4)==s.zeros(2))
    obs=(M*M.T)[1,1].subs(sub)/(2*h*h)
    eq(s.limit(obs,h,0),(X*X+Z*Z)/4+k*Z**2/2)
    drift=h*s.Matrix([-beta*h*X-w*Z/h,-1-h*Z+w*X/h])
    check(drift.applyfunc(lambda u:s.limit(u,h,0))==s.Matrix([-w*Z,w*X]))
print("Planar half-covariance, radial weight and drift checked on both sheets")

# Fully differentiate the Cartesian test in log radius and folded angle.
t,p=s.symbols("t p",real=True)
f=t**2*p+t*p**3+p**2+3*t+5*p
for sign in [1,-1]:
    T=s.log(X**2+Z**2)/2
    P=sign*s.atan(X/Z)
    F=f.subs({t:T,p:P})
    deriv=(s.diff(F,X,2)+s.diff(F,Z,2))*(X**2+Z**2)
    eq(deriv,(s.diff(f,t,2)+s.diff(f,p,2)).subs({t:T,p:P}))
    rot=X*s.diff(F,Z)-Z*s.diff(F,X)
    eq(rot,-sign*s.diff(f,p).subs({t:T,p:P}))
    check(s.simplify(rot-sign*s.diff(f,p).subs({t:T,p:P}))!=0)
def op(F):return s.diff(F,t,2)+s.diff(F,p,2)+4*s.exp(2*t)*s.diff(F,p)
eq(op(1+s.pi**2+t*t/2-p*p),-1-8*p*s.exp(2*t))
check(op(1+s.pi**2+t*t/2+p*p).subs({p:1,t:0})>0)
print("Folded angular signs and barrier verified, reversed signs rejected")

# k=0 compact coordinate t=y/(1+r).
N=(1-t*t)**2*s.exp(t*t)
Y=2*t/(1+t*t);R=(1-t*t)/(1+t*t)
A0=R**2/(1+t*t)**2
eq(s.diff(N,t)/N,-Y*s.diff(Y,t)/(2*A0))
eq(N.subs(t,0),1)
eq(s.limit(N/R**2,t,1),4*s.E)
eq(N*s.diff(Y,t)/A0,2*(1-t*t)*(1+t*t)**2*s.exp(t*t))
print("k=0 normalization checked independently, c_0=4e")
