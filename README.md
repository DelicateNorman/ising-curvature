# Critical Ising magic: a growing band of modes

[Proposed question and partial theorem (PDF)](proof.pdf) · [Text](proof.md) · [Selected checks](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions, including equal supervision and computing resources.

For the second stabilizer Rényi entropy on periodic Ising rings we ask whether the quadratic Taylor coefficient of the same-coupling step converges to a particular constant. The integral is from [Rajabpour, (D.9)–(D.10)](https://arxiv.org/abs/2612.35971v1). We ask about differentiating on the lattice **before** the limit. See the note for the relation to earlier work and the definition of the cutoff.

The partial theorem for review recovers this integral if the number K of angle variations at **each end** grows with K^17/N going to zero. This includes no fixed positive fraction of the band. Nothing in these programs certifies convergence with K=N/2. The proof of the discrete generating-function bounds and the limit needs mathematical review.

## Reproduction

Python with assertions enabled, tested with NumPy 2.5.5, SciPy 1.18.1 and python-flint 0.9.0. In an environment with these packages:

```sh
python -B curvature.py
python -B integrate.py
python -B grid.py
python -B spin.py
OPENBLAS_NUM_THREADS=1 python -B minors.py
```

- **curvature.py** encloses the integral alone. In Section 13 the term ratio gives a residual polynomial by clearing denominators. The code constructs it with rational coefficients, checks cancellations, bounds its tail and uses Arb for the initial terms and all final interval operations. It checks the exactly known J1 and certifies distance less than 7e-16 from 1.832613677537327. Separate changes to the initial term (factor 1+1e-12), the last ratio denominator (+1), the residual factor (divide m+1 by 3 instead of 2), and the claimed decimal (+2e-15) each triggered an assertion. These are sensitivity checks, not an exhaustive test.
- **integrate.py** checks the three contributions by direct numerical quadrature in the two sine variables of [Appendix D](https://arxiv.org/abs/2612.35971v1) and the angle, using elliptic and elementary averages for two terms. A first version linear in the angular integration variable missed a narrow layer near the corner and gave 1.8326131904 at order 512. Squaring that variable to resolve the peak gives 1.83261367753946 at the same order. Neither quadrature provides a rigorous remainder.
- **grid.py** compares ordinary and translated Pfaffians with enumeration at 2N roots, N=3 through 6, for a complex test ratio. The discrepancy was below 1e-15. Deleting the folded entry between the last two indices spoils agreement. Odd N tests the ensemble only.
- **spin.py** diagonalizes the original spin Hamiltonian at criticality. It uses the reduced resolvent to get both Taylor corrections to the normalized eigenvector. Walsh transforms over all Z masks at each X flip give all Pauli amplitudes up to phases. The reported full coefficients for 4, 6 and 8 sites agreed with minors to within 5e-15.
- **minors.py** enumerates subsets and prints N, the coefficients for one and two mode pairs, and the full coefficient. N=2 is an auxiliary determinant check (the two-pair mask then selects everything). For N=12 there are 2,704,156 subsets. It checks the total weight and the one-pair identity. Floating-point Vandermonde solves can become ill-conditioned; this is a small-size diagnostic. Do not use this calculation to extrapolate or certify the limit.

To rebuild the PDF with Pandoc, TeX Live, newtx and Source Sans Pro:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

The trajectory file contains selected public observations, not the full session. Research, derivations, checking, code and writing assisted by OpenAI Codex (gpt-6.3-astra xhigh). Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
