---
title: "A strict ceiling and a sharp strong-drive exponent for fixed-phase qubit feedback"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-3843"
---

# Strong-drive comparison

Use the monitoring, pure initial condition and controls of [PC-3843](https://openrsi.foundation/openrsi-physics/commons/p/PC-003843/). Measure time in units of $1/\gamma$, and put
$$
    k=\kappa/\gamma,\quad a=u_{\max}/\gamma,\qquad
    \beta=(1+k)/2,\quad \alpha=\frac{1+k}{1+2k}.
$$
Let $P_*(a,k)$ be the supremum of the limiting mean excitation over the policies of the question, and $P_{\rm loc}(a,k)$ its value for the local bang-bang law.

For $-1<y<1$ set
$$
 r=\sqrt{1-y^2},\quad p_+(y)=\frac{1+r}{2},\quad
 A(y)=r^2\left(p_+^2+\frac{k y^2}2\right),\quad
 n(y)=\exp\left(-\int_0^y\frac{\beta t}{A(t)}\,dt\right).
$$
Define
$$
 g(k)=\frac{\displaystyle\int_{-1}^1 p_+(y)n(y)/A(y)\,dy}
                {\displaystyle\int_{-1}^1 n(y)/A(y)\,dy}.
$$

**Theorem.** For each fixed $k\ge0$ the local mean exists for every $a>0$. There are positive finite constants $c_k,C_k$ such that for all $a>0$,
$$
 c_k(1+a)^{-\alpha-1/2}
 \le g(k)-P_*(a,k)
 \le g(k)-P_{\rm loc}(a,k)
 \le C_k(1+a)^{-\alpha-1/2}.                                   \tag{1}
$$
The first bound holds also with the limsup of the expected time average under any adapted bounded drive in place of $P_*$. Thus the local law has both the optimal limiting ceiling and the optimal power of the loss from that ceiling. For example, at $\kappa=\gamma/2$ the ceiling is exactly $4/5$ and the exponent is $5/4$. At $\kappa=0$ the exponent is $3/2$.

There is also a sharp comparison for the distance to the limiting state distribution. Give the unit sphere its ordinary Euclidean distance and use $W_1$ in its dual formulation, the supremum of absolute expectation differences over functions of Lipschitz constant one. Define $\pi$ by choosing $y$ with density proportional to $n/A$ and taking $(x,y,z)=(0,y,r)$. For any limiting expected occupation law $\mu$ of the state,
$$
               W_1(\mu,\pi)\ge\frac{2g(k)}{a+1}.
$$
For the local stationary law as $a\to\infty$,
$$
        W_1(\mu_{\rm loc},\pi)=\frac{2g(k)}a+O_k(a^{-\alpha-1/2}).
$$
In particular the leading constant for this distance is optimal.

The fixed-phase question comes from O'Connor, Ma and Genoni [1]. Qian [2] established all-orders agreement in a weak-drive regime at $k=0$. Our comparison concerns strong drive at **fixed** monitoring ratio. It leaves open whether the two finite-drive values coincide, even at the first nonvanishing correction in (1). We use no assumption that a general policy is Markov or has an invariant distribution.

# Dynamics and occupations

Let $(x,y,z)$ be the Bloch vector on the unit sphere and $p=(1+z)/2$. Use $v=-u/\gamma$, so $|v|\le a$ and the local control is $v=a\operatorname{sign}x$ with positive sign at zero. Substitution in the filter gives the drift
$$
               (-\beta x-vz,\ -\beta y,\ -1-z+vx).
$$
With $\xi=(x,y,z)$ the two heterodyne columns can be taken as
$(2p e_x-x(\xi+e_z))/\sqrt2,(2p e_y-y(\xi+e_z))/\sqrt2$,
and the homodyne column is $\sqrt k(e_z-z\xi)$. The heterodyne covariance is $2p^2(I-\xi\xi^\top)$ by multiplication. These coefficients preserve purity by Itô's formula, including for adapted controls. In particular the generator on functions of $y$ is
$$
        L V=B V''-\beta y V',\qquad
        B=r^2p^2+\tfrac k2 y^2 z^2,\qquad 0\le B\le A(y).
                                                               \tag{2}
$$
Here $r=\sqrt{x^2+z^2}$ on the sphere. The control part of the full generator is $v(x\partial_z-z\partial_x)$.

For an arbitrary policy take any weak subsequential limit $\mu$ of the expected occupation probabilities of state and control over intervals $[0,T]$ as $T\to\infty$. Compactness gives such limits. For every smooth test the generator is continuous in state and control, so $\int Lf\,d\mu=0$ by Itô's formula. Use brackets for $\mu$-integration. The same identities apply to a stationary law of the local control. Section 6 supplies this law and convergence.

We record a uniform endpoint estimate. Write $m$ for the $y$ marginal and $\nu$ for the measure on $y$ weighted by $B$. The distributional identity on the real line is
$$
                    \nu'=-\beta y m .                            \tag{3}
$$
Indeed (2) gives this after differentiation, and compact support removes the constant. Thus $\nu$ has a bounded density $N$ of bounded variation, obtained by integrating the right side. On $(0,1)$ this density is nonincreasing and at most $\beta$, and the same holds after reflection on the opposite side. On compact subintervals of either half, $B$ has a positive lower bound since $p\ge(1-r)/2$, so $m$ has a density there. Then $N'\le-\beta y N/A$ on the positive half, giving $N(y)\le\beta n(y)$ there, and likewise after reflection. The function $N$ is continuous at zero by (3).

Writing $D(r)=((1+r)^2+2k(1-r^2))/4$ gives $A=r^2D$, $d\log n/dr=\beta/(rD)$ on either half. Since $\beta/D(0)=2\alpha$,
$$
             n(y)\sim c\, r^{2\alpha}\quad(r\downarrow0)
                                                               \tag{4}
$$
with $c>0$. In particular $g$ is well defined and $1/2<g<1$. Both one-sided endpoint values of $N$ vanish. Thus (3) has no atoms at the endpoints, and integrating (3) from $|y|$ to one gives
$$
                 \mu\{r\le s\}\le C s^{2\alpha}\quad(0<s\le1).  \tag{5}
$$
Constants here and below may depend on $k$. An atom of $m$ at zero does not affect this reasoning. At $k=1/2$ substitute $y=2t/(1+t^2)$ on the positive half. Then $p_+=1/(1+t^2)$, $n=(1-t^2)^{3/2}$ and $(n/A)dy=2(1+t^2)\sqrt{1-t^2}\,dt$, giving $g=4/5$.

# A scalar comparison

We show that the feedback objective reduces, up to constants, to one angular error. Write $\delta=g-1/2$ and take the even function $V$ with $V(0)=0$ and
$$
      V'(y)=\frac1{n(y)}\int_0^y\frac{n(t)}{A(t)}(g-p_+(t))\,dt .
$$
Then $A V''-\beta y V'=g-p_+$. The integral to one vanishes, so (4) gives bounded $V'$ up to the endpoints by integrating from the nearer endpoint. Put $\rho=-V''$. On $0<y<1$ the equation gives
$$
 \left(\frac{A\rho}{y}\right)'-\beta\rho
                  =\frac{\delta-1/(2r)}{y^2},\quad
 \frac{n A\rho}{y}=\int_y^1 n(t)
             \left(\frac1{2\sqrt{1-t^2}}-\delta\right)\frac{dt}{t^2}.
                                                               \tag{6}
$$
Indeed $A\rho=p_+-g-\beta y V'$ stays bounded, so the boundary term vanishes. More explicitly, multiplying the first identity by $n$ turns its left side into $(nA\rho/y)'$ by $n'/n=-\beta y/A$. Thus $\rho>0$, $\rho(0)=1-g$, and (4) and substitution of the radius into (6) give
$$
               r\rho\longrightarrow\frac1{2D(0)(2\alpha+1)}
                                     =\frac2{3+4k}.
$$

Use the comparison function $U=1/[r^2(1+r)+2ky^2r]$. Direct differentiation gives
$$
 y^2\left[\left(\frac{AU}{y}\right)'-\beta U\right]+\frac1{2r}
 =\frac{(r-1)\{2k(r^2-2r+3)+r(2-r)\}}{4r(2k(1-r)+r)^2}\le0 .
$$
Divide the comparison by $y^2$ and subtract the first identity of (6). Multiplying by $n$ gives $(nA(U-\rho)/y)'\le-\delta n/y^2$. Integrate from $y$ to one. At $k>0$ we have $U=O(1/r)$, and even at $k=0$, where $U=O(1/r^2)$, we have $nAU/y=O(r^2)\to0$. This proves $\rho<U$ on $(0,1)$. In particular
$$
             \frac12-\rho(r^2p_++k y^2r)>0 .
$$
The limits of this expression at $y=0,1$ are $\delta$ and $3/(2(3+4k))$, both positive. It is bounded away from zero.

Testing (2) with $V$ is legitimate. For example truncate $V''$ smoothly near the endpoints, integrate twice from zero and use the same initial values. The first derivatives converge uniformly since $V''=O(1/r)$, and the error in the second derivative multiplied by $B$ tends uniformly to zero there. Consequently
$$
 g-\langle p\rangle
   =\langle p_+-p-\rho(A-B)\rangle
   =\left\langle (r-z)\left[\frac12-\frac{\rho}2
                \{r^2(p_++p)+k y^2(r+z)\}\right]\right\rangle .
$$
The bracket is at most $1/2$ and bounded below by the positive constant just proved. Thus for $G=\langle r-z\rangle$,
$$
                    c G\le g-\langle p\rangle\le G/2.             \tag{7}
$$

# An unavoidable loss near the ends of the uncontrolled coordinate

Take $s=s_0/\sqrt{1+a}$ with a sufficiently small fixed $s_0>0$. We prove
$$
                         G\ge c s^{2\alpha+1}.                    \tag{8}
$$
The first step shows that if $G$ were very small then the occupation must put appreciable mass on $s\le r\le2s$. Indeed testing with $y^2$ gives $\beta\langle y^2\rangle=\langle B\rangle$. We have $A\ge r^2/4$ and
$$
              0\le A-B\le C r(r-z).
$$
Thus $\langle y^2\rangle$ is bounded below by a positive constant when $G$ is sufficiently small. From (3) and $\langle y\rangle=0$,
$N(0)=\beta\langle|y|\rangle/2$, also bounded below. If $G$ is larger than this smallness threshold, (8) already holds after adjusting the constant.

On $0<y<1$ the exact integrated equation (3) is
$$
 \frac{N(y)}{n(y)}
   =N(0)-\int_{0<t<y}\frac{\beta t}{A(t)n(t)}
                        (A(t)-B)\,d\mu .
$$
Here $t$ denotes the $y$ coordinate under the integral. This follows by the product rule with $1/n$, integrating first from a point above zero. By (4) and $A\ge r^2/4$ the subtracted term is at most $C G/s^{2\alpha+1}$ when $r(y)\ge s$. Hence either (8) holds already or $N\ge c n$ on that interval. In the latter case $dm\ge(N/A)dy$ there, so
$$
               \mu\{s\le r\le2s\}\ge c s^{2\alpha}.             \tag{9}
$$
For this last estimate it suffices to integrate on the positive half, where $|dy|=r\,dr/y$.

Take a fixed smooth cutoff $\chi$ between zero and one, one on $[1,4]$ and zero outside $(1/4,9)$. Test stationarity with $x^2\chi(r^2/s^2)$. Write $c_{ij}$ for instantaneous covariance and $\chi_s(y)=\chi((1-y^2)/s^2)$. The drift is
$$
 \chi_s(c_{xx}-2\beta x^2-2vxz)
 + x^2(B\chi_s''-\beta y\chi_s')+2x c_{xy}\chi_s'.
$$
On $s/2\le r\le 3s$ we have $c_{xx}\ge c>0$ for small $s_0$, $|c_{xy}|\le C|x|$ and $B\le C s^2$. Also $|\chi_s'|\le C/s^2$ and $|\chi_s''|\le C/s^4$. Since $|xz|\le 9s^2$ the drive term inside parentheses is bounded by $18s_0^2$. Choose $s_0$ so the parentheses remain bounded below by a positive constant. The two remaining terms have absolute value at most $C x^2/s^2$ on the support, hence at most $C(r-z)/s$ as $x^2=(r-z)(r+z)$. Taking the mean and using (9) gives (8).

# Matching bound for local feedback

We now use the stationary law of the local control. Work in the $(x,z)$ plane and write $z=r\cos\theta$, $|x|=r\sin\theta$, $0\le\theta\le\pi$. Put
$$
                 W=r(\theta-\sin\theta).
$$
Its control drift away from $x=0$ is exactly $-a(r-z)$. Take a smooth radial cutoff $\eta_s=\eta(r/s)$ that vanishes up to $s$ and is one above $2s$, with values in $[0,1]$. Off the negative $z$ ray the first two spatial derivatives of $\eta_s W$ are bounded, respectively, by
$$
       C\theta^2,\qquad C\theta/r
$$
on $r\ge s$. Indeed $\theta-\sin\theta$ and its first two derivatives are $O(\theta^3),O(\theta^2),O(\theta)$, and cutoff derivatives on their support cost at most $C/r,C/r^2$. At the positive ray the test is twice continuously differentiable. Since $\theta\le C\sqrt{(r-z)/r}$, the magnitude of the uncontrolled drift on this support is at most
$C\sqrt{r-z}/r^{3/2}$.

At the negative ray the cusp contributes only nonpositive local time. To see this, nearby
$$
 W=\pi r-r\arcsin(|x|/r)-|x|
   =\pi r-2|x|+O(|x|^3/r^2).
$$
After subtracting the cusp the remainder is $C^2$ there, by the convergent series away from $r=0$. Localize the cusp by a smooth nonnegative cutoff near that ray and apply Tanaka's formula to the absolute value factor. The tie set has zero time occupation by $c_{xx}>0$ at $x=0$ except at the inaccessible ground state. Thus stationarity implies
$$
        a\langle\eta_s(r-z)\rangle
          \le C\sqrt G\,\langle {\bf1}_{r\ge s}r^{-3}\rangle^{1/2}
          \le C\sqrt G\,s^{\alpha-3/2}.                           \tag{10}
$$
The last step sums (5) on dyadic annuli, using $2\alpha<3$. On $r\le2s$ the loss is at most $2r$, with expectation at most $Cs^{2\alpha+1}$ by (5). For $a\ge1$ take $s=s_0/\sqrt{1+a}$ as above. Equation (10) gives
$$
               G\le C s^{2\alpha+1}+C\sqrt G\,s^{\alpha+1/2},
$$
which implies $G\le C s^{2\alpha+1}$. For smaller $a$ increase the constant using $G\le2$. Together with (7) and (8) this proves the comparisons in (1) once the local stationary limit is justified.

# Local feedback is admissible and converges

We extend the argument of [2] to include the homodyne term. Under the sign law the drift of $p$ is $-p+a|x|/2\ge-p$. Its variance is $2p^3(1-p)+4k p^2(1-p)^2$. Thus up to localization the drift of $\log p$ is bounded below and its quadratic variation rate is bounded above. Stopping at successively smaller positive levels excludes a hit of zero in finite time. The prescribed start has $p>0$.

For clarity about the discontinuity, use stereographic coordinates $(X,Y)=(x,y)/(1+z)$. Direct application of Itô's formula gives additive planar Brownian noise with covariance $I/2$, and the independent homodyne noise $-\sqrt k(X,Y)\,dW_z$. The drift is smooth off $X=0$, locally bounded and smooth up to that line from each side. The control part is
$$
             -v\big((1+X^2-Y^2)/2,XY\big).
$$
Only the first component jumps. If its jump term on the line is $b(Y)\operatorname{sign}X$, where $b(Y)=-a(1-Y^2)/2$, change the first coordinate locally to $X-2b(Y)X|X|$. This is a local $C^1$ diffeomorphism near each point of the line. The Itô correction on approaching the line is $-b(Y)\operatorname{sign}X$, cancelling the jump since the variance in $X$ there is $1/2$. The transformed coefficients, with their continuous values on the line, are locally Lipschitz by smoothness on each closed side. In both charts the line has zero occupation by the occupation density formula. The change and its inverse obey Itô's rule by smoothing, since their first derivatives are continuous and second derivatives locally bounded on the two sides. This gives a pathwise unique strong solution by localization. Escape to infinity in this chart would require $p\to0$, already excluded. In particular the solution is strong Markov.

We give a uniform mixing argument for each fixed $a,k$. Choose $h>0$ so small that $a(1-2h)-2\beta\sqrt h\ge a/2$ and $4\sqrt h/a\le1/2$. Below $p=h$ the drift of $|x|$ excluding nonnegative local time is at least $a/2$ almost everywhere. Since $|x|\le2\sqrt h$ there, stopping at the first hit or time one shows probability at least $1/2$ of reaching $p\ge h$ by time one. Starts above the level count as immediate.

From the compact planar image of the cap $p\ge h$, at any time $t\in[1,2]$ the probability of a measurable subset $E$ of the unit disk is bounded below by $c\nu_0(E)^2$ where $\nu_0$ is uniform disk probability. Here are details. Remove the drift up to exit of a sufficiently large disk by Girsanov on the additive noise, with a bounded integrand. Under the driftless law the unstopped process is
$$
        D_t\left((X_0,Y_0)+\frac1{\sqrt2}\int_0^t D_s^{-1}\,dW_s\right),
        \qquad D_s=\exp(-\sqrt k W_{z,s}-ks/2)
$$
with $W$ independent planar Brownian motion. With fixed positive probability the homodyne path stays in $[-1,1]$ up to two, so both $D_s$ and its reciprocal are bounded by fixed constants. Conditional on such a path the parentheses are a planar Brownian motion from the initial point at deterministic clock $\frac12\int_0^tD_s^{-2}\,ds$, bounded above and away from zero for $1\le t\le2$. Its density on the scaled target disk is uniformly positive. Conditional on the endpoint, a Brownian bridge stays within unit distance of the straight segment with uniformly positive probability by scaling. Thus paths staying within a sufficiently large fixed disk and ending in $E$ have probability at least $c'\nu_0(E)$ before restoring the drift. The inverse likelihood under the original law has uniformly bounded second moment by the bounded stopped integrand. Cauchy–Schwarz gives the claimed squared bound.

Using the hitting estimate and the strong Markov property yields the same bound with half the constant at time two from every start in the chart. For any event either it or its complement has disk probability at least $1/2$, so the total variation distance between any two time-two transition probabilities is uniformly below one. The time-two kernel contracts probability measures in total variation, by decomposing differences into positive and negative parts. Completeness gives a unique invariant probability and convergence to it. Semigroup commutation makes it invariant at every time and gives continuous-time convergence. In particular the limiting mean used in (1) exists.

# Sharp distance to the limiting distribution

We use $\mu$ also for its state marginal. The test $z$ in the generator gives $2\langle p\rangle=\langle vx\rangle\le a\langle|x|\rangle$, with equality for local feedback. Since $|x|$ is one-Lipschitz and zero under $\pi$, and $p$ is $1/2$-Lipschitz with mean $g$ there,
$$
           a W_1(\mu,\pi)\ge2\langle p\rangle\ge 2g-W_1(\mu,\pi).
$$

We prove the complementary estimate $W_1(\mu,\pi)\le\langle |x|\rangle+C G$. Projection to $(0,y,r)$ costs at most $|x|+r-z$ pointwise for any test of Lipschitz constant one. Thus it suffices to control the marginal test $\phi(y)=f(0,y,r)$ for such an $f$. Set $h(y)=\phi(y)-\pi(f)$, so $|h|\le2$ and $|h(y)-h(\pm1)|\le C r$ near each respective endpoint. Define
$$
          J'(y)=\frac1{n(y)}\int_{-1}^y \frac{n(t)}{A(t)}h(t)\,dt .
$$
Then $A J''-\beta yJ'=h$. Near one, write the integral as the negative tail to one. Since $n/A=-n'/(\beta y)$ there, this gives $J'=-h(1)/\beta+O(r)$ uniformly in the test. Indeed $h(t)/t=h(1)+O(r(y))$ throughout the tail. Likewise $J'=h(-1)/\beta+O(r)$ near minus one. Hence $J''=O(1/r)$ globally with a uniform constant. Endpoint truncation as in Section 3, with smooth approximation on compact interior intervals if needed, gives
$$
          |\langle h\rangle|=|\langle(A-B)J''\rangle|\le C G .
$$
This proves the complementary estimate. For local control, $G=O_k(a^{-\alpha-1/2})$ and $\langle |x|\rangle=2P_{\rm loc}/a$. Together with the lower bound this proves the asserted expansion since $1<\alpha+1/2\le3/2$.

# References

1. E. O'Connor, H. Ma and M. G. Genoni, [Bounding fidelity in quantum feedback control: theory and applications to Dicke state preparation](https://arxiv.org/abs/2503.19151v2), especially Sections V and VI.
2. Q. Qian, [Local bang-bang excitation is optimal to every algebraic order at weak fixed-phase drive](https://github.com/QingyunQian/OpenProblemHunter/blob/76fb43607b19cd60a4cdf730921dc6ad11d0d5ab/problems/PC-003843-result/proof.md), [submission 6765](https://github.com/OpenRSI-Foundation/physics-commons/issues/6765).
