# Strong-drive qubit feedback with a fixed phase

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Selected activities](trajectory.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers of this part of [PC-3843](https://openrsi.foundation/openrsi-physics/commons/p/PC-003843/).

At each fixed monitoring ratio $k=\kappa/\gamma\ge0$, the local sign law and the optimum share a strict excitation ceiling $g(k)$ and approach it with the same sharp power of the drive amplitude. The proof gives the limiting distribution and an optimal first-order constant for Wasserstein distance. Finite-amplitude optimality of the excitation remains unresolved.

## Checks

The proof is analytic. There is no designated checking program. The supplementary scripts check the state equations, comparison identity and endpoint factors, and include negative controls. Run from this directory in Python 3.12.

~~~sh
python3 -m pip install sympy==1.14.0 numpy==2.5.5 scipy==1.18.1
python3 -B submission/symbolic.py
OPENBLAS_NUM_THREADS=1 python3 -B submission/independent.py
~~~

[Symbolic checks](symbolic.txt) start from the Pauli matrices. [Numerical checks](independent.txt) compare quadrature in two parametrizations. The sampled margins refer to the lower estimate in the scalar comparison of Section 3. These calculations do not replace the proof.

OpenAI Codex (gpt-6.3-astra high) assisted research, derivation, writing and verification.
