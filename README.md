# Leading loss and rigidity for fixed-phase qubit control

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Selected activities](trajectory.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers of this part of [PC-3843](https://openrsi.foundation/openrsi-physics/commons/p/PC-003843/).

The paper determines the leading loss constant of the local policy in the strong-drive limit at every fixed monitoring ratio. When the ratio tends to zero, including identically zero, the same constant at zero holds for the optimal value. The rescaled joint occupations of states and controls also agree for every sequence attaining that leading coefficient. These results build on the estimates in [submission 9676](https://github.com/OpenRSI-Foundation/physics-commons/issues/9676). They leave finite-drive optimality and equality of the leading constants at a fixed positive monitoring ratio open.

## Supplementary checks

The proof is analytic. There is no designated checking program. Run from this directory with Python 3.12.

~~~sh
python3 -m pip install sympy==1.14.0 numpy==2.5.5 scipy==1.18.1
python3 -B submission/symbolic.py
OPENBLAS_NUM_THREADS=1 python3 -B submission/strip.py
~~~

[Symbolic checks](symbolic.txt) start from the physical noise columns, verify scaling on both sheets and test the folded signs. [Numerical checks](strip.txt) solve the zero-ratio angular equation on finite grids. Those values have discretization and truncation errors. The exact constant is defined in the proof by a uniquely normalized stationary equation.

OpenAI Codex (gpt-6.3-astra high) assisted research, derivation, writing and verification.
