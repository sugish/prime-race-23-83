# Checking the refined −23 zero intervals below 5,000

The selected witness uses 7,015 positive ordinates for the quadratic character of conductor 23 and 11,534 for the weight-one series. In each table an integer tick $t$ represents the closed interval $[(t-1)/10^{450},(t+1)/10^{450}]$. The endpoints used in the relation checks are also the endpoints used here.

From the repository root, the first command runs direct spot checks. The next two check every endpoint, one series at a time.

```sh
uv run replay/refined_low23.py
uv run replay/refined_low23.py --all --family chi
uv run replay/refined_low23.py --all --family f
```

The spot checks evaluate the first and last quadratic intervals with FLINT's Dirichlet $L$-function and the first two weight-one intervals with the incomplete-gamma expansion of the Mellin integral. Both quadratic samples give a positive left endpoint and a negative right endpoint. The weight-one samples give left signs $+,-$ and opposite right signs. [Quadratic Hardy function](refined23.py) · [Direct Mellin and Fourier evaluators](refined83_engine.py)

The all-endpoint commands reuse the rotated theta integral and blocked Fourier transform. They evaluate the fixed endpoints directly with ball arithmetic. The uniform error added before testing each sign includes truncation of the theta series and contour, sampling error and interpolation error. The two grids below use strip half-width $1/40$, rotation angle $\pi/2-1/32$, contour truncation at 14, transform length $2^{21}$ and block length $2^{18}$. Both runs require disjoint opposite signs in every box and alternating left-endpoint signs in increasing height.

| Series | Working precision (bits) | Sampling denominator | Interpolation order | Theta truncation parameter |
|---|---:|---:|---:|---:|
| Quadratic | 1,930 | 8,400 | 740 | 1,250 |
| Weight one | 2,080 | 9,100 | 840 | 1,380 |

The launcher hashes the three public tick tables against the relation checker's commitments and uses exact rational arithmetic to place each refined interval strictly inside its corresponding coarse interval. The coarse argument-principle replay establishes the total count with multiplicity. Together with its disjoint coarse sign changes, that count gives one simple zero per coarse box. A new sign change inside each refined box then locates that same zero to the precision needed by the witness. [Endpoint checks](refined_low23.py) · [Coarse boxes and contour counts](zero_provenance.md) · [Relation filters](relations_quartic23.md)
