# Final nine free residuals under the balanced condition

The independent quadratic-element descent left nine residuals from the 340 initial split-prime candidates in the two input ranges. Its surviving indices agree with the nine triples recorded here. Each row uses \(42^6R=F^6-A^6-B^6\) and \(R/N\in\mathbf Q^{\times6}\). The target equation for its remaining bases is \(1+X^6+(1-X)^6=NW^6\).

| \(F\) | Good primes shrinking the labels | Further prime of the residual | Final obstruction |
|---:|---|---:|---|
| 209467 | 19 | 5128861237 | Empty pair of Kummer images |
| 210907 | 13 | 2532991 | Empty pair of Kummer images |
| 249079 | 13, 19 | 21264751498889994363217 | Empty pair of Kummer images |
| 349729 | 19 | 33521746276891963113203 | Empty pair of Kummer images |
| 354253 | 5 | 38723 | No zero-sum triple of direct labels |
| 354289 | 5, 19 | 112481 | Empty pair of Kummer images |
| 356801 | 5, 19 | 130942859691256702316533 | Empty pair of Kummer images |
| 366283 | 5, 19 | 2741 | Empty pair of Kummer images |
| 380089 | 19 | 273066454180459855452601 | Empty pair of Kummer images |

Run \(\texttt{python scan.py}\) in this directory. It reads the two surviving-element lists, checks the integer identities and the proven factorization, recalculates and certifies the global 2-covers, and verifies the square polynomial identities in the cubic algebra and the good-prime cosets. Each numbered file stores the actual coefficients and all local primality, parametrization and Kummer data needed by the verification routine. The exceptional row follows from the three rational cyclic normalizations being collinear on the direct elliptic curve. The local character computations and the explicit positive control are documented with the 28 independently constructed balanced seeds. [Global collinearity and control](../balanced/README.md) · [Computation](scan.py) · [Results](results.txt)
