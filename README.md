# PC-1988 · How heavy can the lightest extra Higgs be?

*Uniqueness of the 125 GeV Higgs boson versus existence of extended scalar sectors*

Fix the mass and vector coupling of one neutral scalar. How high can **all** the
other physical scalar masses be pushed at once? For any finite number $N\ge2$
of canonical hypercharge-$1/2$ doublets, the answer is the same as for two.
The [proof](PROOF.md) gives a necessary **and** sufficient semidefinite program
(SDP), including the option to fix the tree trilinear coupling at the same time.
The original potential need not conserve CP or obey a discrete flavor symmetry.

The vacuum must be a global neutral minimum, possibly tied. Unitarity means the
full high-energy, gaugeless tree **scalar contact** test, including Goldstones.
The proof reduces all 36 two-body channels without dropping a spectral constraint.

## Two hypothetical inputs

At $v=246$ GeV, $m_h=125$ GeV and $\kappa_V=99/101$, let $M_*$ be the maximum
over allowed potentials of the minimum mass of any physical scalar other than $h$.

| Tree trilinear input | Certified open enclosure for $M_*$ (GeV) |
|---|---:|
| Unrestricted | $(789.685,\ 789.688)$ |
| $\kappa_\lambda=1$ | $(615.111,\ 615.114)$ |

Fixing even a Standard Model value for the cubic lowers this ceiling by more
than 174 GeV. The intervals enclose **optima**, not individual masses. The
feasibility theorem is exact; the endpoints are rational bounds, not claimed
exact values of the optima. At exact alignment there need be no finite ceiling.

## Reproduce offline

Tested with Python 3.13.13 and SymPy 1.14.0. With Python installed, the only
direct package dependency is `sympy==1.14.0`. Once installed, run:

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 certify_pc1988.py
```

The [verifier](certify_pc1988.py) needs no network, solver, random seed or
external witness files. It derives the channel decomposition from Cartesian
fields, checks conjugation and vacuum identities, brackets $\pi$, and verifies
both archived primal/dual pairs by exact arithmetic. It prints rational bounds
on $T_*=M_*^2/v^2$ and exits unsuccessfully if a check fails.

## Interpretation

This is a conditional doublet-sector result, not evidence for Higgs uniqueness,
an LHC exclusion, or a bound on singlet portals. It does not test finite-energy
exchange, loop corrections or running. For the experimental assumptions that
would be needed, and the relation to earlier mass bounds, see the final two
sections of [PROOF.md](PROOF.md). [AI_TRAJECTORY.md](AI_TRAJECTORY.md) records
how the package was prepared. License: [Apache-2.0](LICENSE).
