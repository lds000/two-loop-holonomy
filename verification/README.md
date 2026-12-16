# Reproduce the two-loop calculation

Run these commands from the repository root. The tested environment used Python 3.11, NumPy 2.2.6 and SymPy 1.14.0. After installing the packages, both programs run offline without a quantum backend.

```sh
python -m pip install numpy==2.2.6 sympy==1.14.0
python -B verification/verify.py
python -B -m unittest discover -s verification -v
```

The first program prints the predictions recorded in [results.json](results.json). The tests compare the computed and saved records. Fractions and algebraic expressions appear as strings to preserve exact values. The field names ending in `_rounded` identify the only decimal approximations in the file.

## Two ways to compute the spectrum

[verify.py](verify.py) starts from two integer tuples per network. Each tuple $(a,b,c,d)$ represents $(aI+i b X+i c Y+i d Z)/\sqrt{a^2+b^2+c^2+d^2}$ in the Pauli basis. The calculation keeps the normalization implicit. This makes all entries of the resulting rotation matrices rational.

1. Conjugate each Hermitian basis matrix by the link. Stack six transported differences in a $24\times20$ matrix $G$. The directed edges are $01,12,20,03,34,40$ in that order. Only $20$ and $40$ carry nonidentity transports, for $A$ and $B$ respectively. Compute the characteristic polynomial of $G^{\mathsf{T}}\operatorname{diag}(w_e I_4)G$ directly.
2. Multiply the two-dimensional gates, compute the four return losses, then obtain $S,D$ from those losses. Compare the exact polynomial for unit weights to the factorization in the paper.

The matrices $A$ and $B$ act on a qubit. Their four-dimensional conjugation actions fix one scalar coordinate and rotate three spatial coordinates. The group sizes refer to the rotations. Matrix words act rightmost first. For instance, `BBA` applies $A$ and then $B$ twice.

## Results

The common equal-weight power sums of orders one through six are 48, 176, 756, 3536, 17388 and 88088. Every example has $S=3/2$ and $D=2$. Doubling the first three weights increases the trace from 48 to 72 in the original units. The thirteenth eigenvalue counts multiplicity in ascending order, starting at one.

| Generated rotations | Loss for $B^2 A$ | Loss for $(BA)^3$ | Doubled left, trace of $L^3$ | Doubled left, eigenvalue 13 |
| --- | ---: | ---: | ---: | ---: |
| Dihedral, order 8 | 1/2 | 1 | 2928 | 4.7589179105 |
| Tetrahedral, order 12 | 1 | 0 | 2970 | 4.2220885239 |
| Dense in $SO(3)$ | 3/5 | 1 | 14724/5 | 4.5503273099 |

The weighted eigenvalues come from rational root isolation of each exact characteristic polynomial. Both endpoints of each interval round to the displayed value. Subtracting the intervals before rounding gives a dense-minus-tetrahedral difference of 0.3282387860.

## What the checks establish

- The finite examples close under exact matrix multiplication after 8 and 12 distinct rotations. Reaching the enumeration guard would be inconclusive.
- In the dense example, $2\cos\theta_A=-2/5$. Finite order would make this a sum of two roots of unity and hence an algebraic integer. A rational algebraic integer must be integral. Thus powers of $A$ are dense in its circle of axial rotations. Since $D>0$ and $B$ is not a half-turn, $B$ moves the unoriented axis. Conjugation supplies a second circle. Their two generators and their Lie bracket span $\mathfrak{so}(3)$, so the closure is $SO(3)$.
- [The tests](test_verify.py) check the Schur complement identities, Newton sums, both held-out loss formulas, unequal weights, the candidate finite angles in the interior of the family and an example where three measurements agree but the spectra differ.
- A separate NumPy implementation uses Rodrigues rotations at 101 equally spaced values of $x$ from $1/2$ to $1$ and both signs of the axis dot product. Its agreement with the reference spectrum is a numerical check. The paper supplies the argument for the entire continuum and for arbitrary fixed third words.

These calculations concern ideal matrices. They contain no experimental measurements.
