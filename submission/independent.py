"""Checks of the stationary integrals. These comparisons are supplementary."""
from math import cos, exp, log, pi, sqrt
from scipy.integrate import quad
from scipy.special import roots_jacobi
import numpy as np

def require(b):
    if not b:raise ArithmeticError("comparison failed")

def test(k):
    d0=(1+2*k)/4
    beta=(1+k)/2
    alpha=beta/(2*d0)
    def D(r):return ((1+r)**2+2*k*(1-r*r))/4
    def n0(r):
        # Integrate after removing the singular power at radius zero.
        z=quad(lambda t:-beta*(2+(1-2*k)*t)/(4*d0*D(t)),1,r,epsabs=1e-13)[0]
        return r**(2*alpha)*exp(z)
    def mass(t):return n0(cos(t))/cos(t)/D(cos(t))
    def integral(f):return quad(f,0,pi/2,epsabs=1e-12,epsrel=1e-12)[0]
    g=integral(lambda t:mass(t)*(1+cos(t))/2)/integral(mass)
    # Independent half-angle parametrization with Jacobi quadrature.
    t,w=roots_jacobi(256,2*alpha-1,2*alpha-1)
    factor=(np.exp(t*t) if k==0 else (1+2*k*t*t)**(-beta*(2*k-1)/(k*(1+2*k))))
    w=w*factor*(1+t*t)**2/(1+2*k*t*t)
    g2=np.sum(w/(1+t*t))/np.sum(w)
    require(0.5<g<1 and abs(g-g2)<2e-10)
    if k==.5:require(abs(g-.8)<2e-12)
    if k==0:require(abs(g-.7699957821703)<2e-12)
    margins=[]
    for r in [1e-5,.001,.01,.1,.3,.6,.8,.92,.99]:
        y=sqrt(1-r*r)
        # Integral (6) with radius as independent variable.
        top=quad(lambda t:n0(t)*(.5-(g-.5)*t)/(1-t*t)**1.5,
                 0,r,epsabs=1e-14*r**(2*alpha+1),epsrel=1e-10)[0]
        rho=top*y/(n0(r)*D(r)*r*r)
        require(rho>0)
        margin=.5-rho*(r*r*(1+r)/2+k*y*y*r)
        require(margin>0)
        margins.append(margin)
        if r==1e-5:require(abs(r*rho-2/(3+4*k))<1e-4)
    print(f"k={k:<5} exponent={alpha+.5:.10f} ceiling={g:.10f} sampled margin={min(margins):.8f}")
for k in [0,.1,.5,1,2,10,100]:test(k)
