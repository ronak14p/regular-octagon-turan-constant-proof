# The Turán extremal constant of the regular octagon

Ronak Patel (Avon Labs) · December 13, 2026

[Read the paper](paper/regular-octagon-turan-constant.pdf) · [LaTeX source](paper/regular-octagon-turan-constant.tex) · [Verification receipt](RUN_RECEIPT.md)

For the regular octagon $\Omega_8$ of inradius one, the Turán constant is the supremum of the integral of a continuous positive-definite function supported in the octagon and normalized to one at the origin. A rational certificate on the torus gives

$$
2(\sqrt{2}-1) \le \mathcal{T}(\Omega_8) \le 0.834603207540,
\qquad 1 \le \tau(\Omega_8) < 1.007456,
$$

where $\tau$ divides the constant by the area of the half-sized octagon. Its normalized autocorrelation gives the lower bound. The explicit compact exterior witness gives the slightly weaker upper bound $0.834603208$.

**Square tent obstruction.** For every integer $2 \le N \le 41$, square tent liftings with the support prescribed in the paper have integral at most $0.8284$, strictly below the lower bound above. This includes arbitrary finite Gram index sets with cancellation. The exact Turán constant remains open.

## Reproduce the finite checks

Run from the repository root with Python 3.9 or later. No third-party packages, network access or optimization software are needed.

```sh
python3 -B verify_primary.py
python3 -B verify_independent.py
```

The primary verifier uses scaled integer Chebyshev recurrences. The second uses interval bounds from angle addition and explicitly enumerates symmetry orbits. Both read [the certificate data](certificates/), agree on 41 upper bounds rounded upward to trillionths and handle the case $N=2$ directly. The 16 primary and 17 independent negative controls must all be rejected. The programs check finite arithmetic, leaving the analytic arguments to the reader. To check file integrity, run `sha256sum -c SHA256SUMS.txt`.

## Context and review

Two December 2026 manuscripts already report improvements over lattice packing. [Beating the Lattice-Packing Upper Bound](https://airr.science/papers/ARR-2026-0K6KDFDE9G84ZSMN/) reports $9000657/10640962$. Lluis Eriksson's [Anisotropic Delsarte Separation](https://airr.science/papers/ARR-2026-5NDWACFBKS97ES1R/versions/v1/) describes the rational Chebyshev residual method and reports $0.83844881$ at $N=24$. Independently generated nodes here give $0.836751388082$ at $N=24$ and $0.834603207540$ at $N=41$. The external certificates were not rerun. No priority claim is made.

AI systems assisted development, coding and writing. A separate AI reviewer examined the draft and verification results and reported no blocking issues. Both verifiers were developed within this project. External mathematical peer review remains outstanding.

[License](LICENSE) covers the code and certificate data under MIT and the manuscript under CC BY 4.0.
