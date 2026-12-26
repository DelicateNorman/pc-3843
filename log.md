# Work log for PC-3843

## Prior work and boundaries

We checked the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003843/), public issue index and [Qian's 6765](https://github.com/OpenRSI-Foundation/physics-commons/issues/6765) on 26 December 2026. We read its [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/76fb43607b19cd60a4cdf730921dc6ad11d0d5ab/problems/PC-003843-result/proof.md) and [O'Connor, Ma and Genoni](https://arxiv.org/abs/2503.19151v2), especially Section V and the fixed-phase prescription. We found no earlier solution of the finite-drive comparison in the material checked. The literature search was not exhaustive.

Qian treats weak drive at zero homodyne strength and gives a hitting and mixing argument for that case. Our work extends the latter argument to positive homodyne strength. We obtain a different comparison at strong drive. In all our asymptotics $k=\kappa/\gamma$ is fixed. No estimate uniform as $k$ tends to infinity is claimed.

## Main steps

The fixed-phase control rotates $(x,z)$ with no direct action on $y$. The drift of $y$ is independent of the policy, but its diffusion coefficient depends on both $y$ and $z$. At the best instantaneous alignment $z=\sqrt{1-y^2}$ that coefficient is maximal. We solved the associated scalar Poisson equation, then bounded the second derivative by an explicit supersolution. This retains strict reward loss from misalignment after the change in diffusion is included.

We tested possible failures near the two ends of the uncontrolled coordinate. The limiting scalar law has a nonuniform power at these endpoints. A lower loss bound must allow competing policies to suppress occupation there. Integrating the exact stationary flux relative to its maximal-diffusion solution quantifies the loss already required for such suppression. The remaining case forces a positive mass in an annulus of radius proportional to the inverse square root of drive. An $x^2$ test there shows a matching minimum loss. For local feedback the angle test has a negative cusp at the opposite ray, with a favorable sign in Tanaka's formula. The proof treats this term explicitly.

The same scalar equation with a Lipschitz reward gives the distance to the limiting distribution. The mean absolute abscissa costs exactly twice the local excitation divided by the normalized drive. The other errors are of strictly smaller order for every fixed finite monitoring ratio.

## Independent checks

- The symbolic script computes the drift and noise from $2\times2$ Pauli matrices. The sphere identities are checked by polynomial remainders, and Itô's formula is applied to both stereographic coordinates. It also verifies the differential supersolution, the endpoint powers, and the half-angle calculation at $k=1/2$. Six altered formulas are rejected.
- The numerical script removes the known singular exponent in the radial integral for $n$, then integrates over the inclination. Independently it uses $t=y/(1+\sqrt{1-y^2})$ and Gauss–Jacobi quadrature. In these coordinates the density is proportional to
$$
 (1-t^2)^{2\alpha-1}(1+t^2)^2
 (1+2kt^2)^{-1-\beta(2k-1)/(k(1+2k))}
$$
for positive $k$, with the last factor replaced by $\exp(t^2)$ at zero. The two estimates of $g$ agree to within $2\cdot10^{-10}$ on the tested cases. The program also checks the scalar margins at nine radii for each of seven monitoring ratios. These floating-point comparisons are diagnostics.
- Independent reviews covered the endpoint integrating factor, arbitrary occupation measures, sign of the local-time term, both sides of the annular estimate, existence and convergence of the switching law and the leading Wasserstein constant. We made the $k=0$ comparison endpoint explicit since the supersolution there diverges faster.

The bounds do not identify a common constant multiplying the sharp power of the excitation loss. Agreement to that power does not imply finite-drive optimality.
