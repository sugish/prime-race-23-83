# Reproducing the four-percent comparison

For the selected comparison that separates the two densities at **4.09%**, a dedicated replay starts from the finite zero intervals and fixed polynomials and checks the tail variance budget. [Reconstruct the 4.09% certificate](selected-scope.md)

For \(D=-23,-83\), let \(A_D(x)\) count the primes up to \(x\) represented by \(u^2+uv+6v^2\) and \(u^2+uv+21v^2\), respectively. The event is \(6A_D(x)>\pi(x)\). Its upper and lower logarithmic densities are the limsup and liminf of its cumulative logarithmic frequency.

Assuming GRH for the quadratic Dirichlet and weight-one dihedral \(L\)-functions for each discriminant, the short certificate gives the following bounds. It uses rigorously certified finite zero relations and allows rational dependencies among zero ordinates.

| Replay | Upper logarithmic density for −23 | Lower logarithmic density for −83 |
|---|---:|---:|
| Saved projection bound | 3.999721% | 4.032592% |
| Fixed polynomials, interval replay | 3.999721% | 4.005152% |

## Run

From this directory, run the standard-library calculation with Python 3.11 or later.

```sh
python -I -B verify.py
```

For the interval calculation, run the same program with NumPy and python-flint installed. A recorded environment uses CPython 3.13.15, NumPy 2.5.5 and python-flint 0.9.0.

```sh
python -I -B verify.py --sparse
```

To create the interval environment with uv, the equivalent command is

```sh
uv run --no-project --python 3.13 --with numpy==2.5.5 --with python-flint==0.9.0 python -I -B verify.py --sparse
```

The verifier checks the SHA-256 commitments, assembles the inputs in a temporary directory, and compares its calculation with the saved result. The result fields `upper23` and `lower83` are fractions of one. The field `gap_percentage_points` is already in percentage points. The recorded executions and package versions are in [replay-receipt.json](replay-receipt.json).

## What the calculation checks

Both runs recompute the intermediate variance from the disjoint zero intervals for \(5000<\gamma<10000\), check the associated counts, and combine the finite quartic lower bound, tail variance, projection norm and rounding error using rational arithmetic. The standard run reads a saved bound for the −83 projection norm. The sparse run recomputes that norm from fixed polynomials with outward-rounded ball arithmetic. The two resulting lower bounds both exceed four percent. The finite zero certification, nonresonance computations, finite quartic and far-tail estimates enter as earlier research certificates. Their construction and analytic justification are separate steps.

- [Arithmetic checks and boundary cases](evidence/repo/research-next/audit-method/audit_order.py)
- [Interval projection verifier](evidence/repo/research-next/audit-method/one_projection.py) and [fixed polynomial coefficients](evidence/repo/research-next/audit-method/projection-witness.json)
- [Zero intervals at height 10,000 for the quadratic factor](evidence/old-work/race-three-high/certified83-chi-10000.json) and [the weight-one factor](evidence/old-work/race-three-high/certified83-f-10000.json)
- [−23 finite projection certificate](evidence/repo/research-ultra-1643/upper/projection-redteam-T10000-v2.json) and [−83 finite quartic certificate](evidence/repo/research-ultra-1643/new-audit/n120-cap28-2300-v2.json)
- [Provenance and normalization](PROVENANCE.md) and [member hashes](origin.json)
