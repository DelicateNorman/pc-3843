"""Exact checks from Pauli matrices, scalar comparison and endpoints."""
from sympy import rem, Rational, Matrix, I, eye, symbols, sqrt, trace, cancel, simplify, diff, zeros, factor, pi, integrate

def same(a,b=0):
    if simplify(a-b)!=0*a:raise ArithmeticError((a,b))

x,y,z,v,w=symbols("x y z v w",real=True)
k=w**2
beta=(1+k)/2
s=[Matrix([[0,1],[1,0]]),Matrix([[0,-I],[I,0]]),Matrix.diag(1,-1)]
m=(s[0]-I*s[1])/2
p=Matrix([x,y,z])
rho=(eye(2)+sum((c*a for c,a in zip(p,s)),zeros(2)))/2
def bloch(M):
    return Matrix([trace(M*a).expand().simplify() for a in s])
def D(a):
    b=a.H*a
    return a*rho*a.H-(b*rho+rho*b)/2
def H(a):
    b=a*rho+rho*a.H
    return b-trace(b)*rho

drift=bloch(I*v*(s[1]*rho-rho*s[1])/2+D(m)+D(w*s[2]/2))
J=Matrix.hstack(*(bloch(H(a)) for a in [m/sqrt(2),I*m/sqrt(2),w*s[2]/2]))
same(drift,Matrix([-beta*x-v*z,-beta*y,v*x-1-z]))
same(J[:,2],Matrix([-w*z*x,-w*z*y,w*(1-z*z)]))
V=J*J.T
R=V-J[:,2]*J[:,2].T-(1+z)**2*(eye(3)-p*p.T)/2
for q in R:same(rem(q,x*x+y*y+z*z-1,x))
print("Bloch equations and covariance passed")

X,Y=symbols("X Y",real=True)
R=X**2+Y**2
point={x:2*X/(1+R),y:2*Y/(1+R),z:(1-R)/(1+R)}
stereo=Matrix([x,y])/(1+z)
S=stereo.jacobian(p)
same((S*J).subs(point),Matrix([[1/sqrt(2),0,-w*X],[0,1/sqrt(2),-w*Y]]))
def change(f):
    return sum(diff(f,a)*drift[i]+sum(diff(f,a,b)*V[i,j]/2 for j,b in enumerate(p)) for i,a in enumerate(p))
new=Matrix([factor(change(f).subs(point)) for f in stereo])
same(new.diff(v),Matrix([-(1+X*X-Y*Y)/2,-X*Y]))
print("stereographic drift and noise passed")

r,h=symbols("r h",positive=True)
Y=sqrt(1-r*r)
A=r*r*((1+r)**2/4+w*w*Y**2/2)
U=1/(r*r*(1+r)+2*w*w*Y**2*r)
comparison=-Y**3*diff(A*U/Y,r)/r-beta*Y**2*U+1/(2*r)
target=(r-1)*(2*w*w*(r*r-2*r+3)+r*(2-r))/(4*r*(2*w*w*(1-r)+r)**2)
same(factor(comparison),target)
alpha=(1+k)/(1+2*k)
same(beta/((1+2*k)/4),2*alpha)
same(1/(2*((1+2*k)/4)*(2*alpha+1)),2/(3+4*k))
same(Rational(1,2)-2*k/(3+4*k),3/(2*(3+4*k)))
print("comparison and endpoint powers passed")

t=symbols("t",positive=True)
rr=(1-t*t)/(1+t*t)
yy=2*t/(1+t*t)
Ahalf=A.subs(w*w,Rational(1,2)).subs(r,rr)
# Use exact log derivative and a polynomial after extracting sqrt(1-t^2).
same(factor(-3*t/(1-t*t)+3*yy*diff(yy,t)/(4*Ahalf)))
same(factor((1-t*t)*diff(yy,t)/Ahalf),2*(1+t*t))
same(integrate(2*(1+t*t)*sqrt(1-t*t),(t,0,1)),5*pi/8)
same(integrate(2*sqrt(1-t*t),(t,0,1)),pi/2)
print("k=1/2 ceiling 4/5 passed")
def reject(a,b):
    try:same(a,b)
    except ArithmeticError:return
    raise AssertionError("modified identity accepted")
reject(drift[2],-1-z-v*x)
reject(J[1,2],w*y*z)
reject(new[0].diff(v),-(1+X*X+Y*Y)/2)
reject(alpha,(1+k)/(1+3*k))
reject(factor(comparison),target*(1+Rational(1,10**12)))
reject(2/(3+4*k),2/(3+3*k))
print("six incorrect expressions rejected")
