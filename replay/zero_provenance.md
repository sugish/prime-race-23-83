# Recomputing the finite zero counts

The two prime races use the quadratic Dirichlet series (`chi`) and the weight-one dihedral series (`f`) of conductors 23 and 83. From the repository root, run the following command to locate all the zeros up to height 14, certify the sign at both ends of each new box, match it to the published table, and count zeros with multiplicity by the argument principle.

```sh
uv run replay/zero_provenance.py
```

| Upper height | 23, chi | 23, f | 83, chi | 83, f |
|---|---:|---:|---:|---:|
| 14 | 7 | 6 | 9 | 9 |
| 10,000 | 15,132 | 25,275 | 17,175 | 27,317 |
| 20,000 | 32,471 | 54,962 | 36,557 | 59,047 |

To regenerate all 84,899 coarse enclosures and the four argument-principle counts, run

```sh
uv run replay/zero_provenance.py --height 10000
```

The series can also run separately, for example with `--height 10000 --discriminant 83 --family f`. Earlier runs on the research machine took approximately 1.3 to 3.6 minutes per series at height 10,000. The full Fourier transform uses $2^{20}$ complex samples at 300-bit precision. The command reads the shipped tables and prints the verification result.

To include the 98,138 additional intervals used by the off-diagonal tail estimate, run

```sh
uv run replay/zero_provenance.py --height 20000
```

This run uses the height-20,000 quadrature density $H=13{,}000$, a transform of length $2^{21}$, strip parameter 320 and rotation angle $\pi/2-1/160$. The truncation, discretization, interpolation and horizontal contour errors are evaluated at this height. It uses a single DFT of the full array. For each series the launcher matches every new sign-changing interval below 10,000 against the original coarse table. Above 10,000 it checks containment in the corresponding box in the published height-40,000 table, and in turn containment of that box in the rounded interval used by the pair calculation. The ordered high-band centers rounded down to multiples of $10^{-12}$ must have the same digest as in the tail calculation. [Exact pair inputs and rounded radii](selected_tail.py)

The engine forms the completed functions from their theta integrals. Floating-point interpolation locates candidate sign changes. Ball arithmetic then checks opposite signs at the two endpoints, including the kernel truncation, Fourier sampling and interpolation errors. Inside each published interval of radius $4.1\times10^{-9}$, the replay verifies a new sign-changing interval of radius $4.0\times10^{-9}$. The contour computation uses the top horizontal edge, the gamma factor, the functional equation and complex conjugation. On $\operatorname{Re}(s)=2$ the Euler product bounds $|\operatorname{Im}\log L(s)|$ by $2\log\zeta(2)<\pi$, fixing the branch. Symmetry gives half the total number of zeros in the rectangle $[-1,2]\times[-T,T]$, counted with multiplicity. Equality with the number of disjoint positive-height sign changes certifies a simple zero in each interval and exhausts the rectangle, including the real axis. The contour count takes no root coordinates as inputs. The line and contour calculations share the theta coefficients, quadrature and error estimates. This finite-height count uses no GRH. [Original interval and contour engine](zero_provenance_height.py) · [Launcher and containment checks](zero_provenance.py)

At height 10,000 the launcher uses the original engine parameters. The short example lowers the height, the sampling density and transform size, and changes the integration angle. Separate programs place the unique coarse zeros inside the refined intervals by evaluating both endpoints at higher precision. On the high band the shorter tail replay uses sign receipts while the height-20,000 run reevaluates signs. The infinite tail and transfer to prime counts still use GRH for all four series. [450-decimal low intervals](refined_low23.md) · [450-decimal high intervals](refined23.md) · [650-decimal intervals](refined83.py) · [Finite intervals and tail estimates](selected-scope.md)
