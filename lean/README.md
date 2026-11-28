# Lean checks

With Lean managed by `elan`, the `lean-toolchain` file in each directory selects the required version. Run the following commands from the repository root.

```sh
cd lean
lean FinalOrder26.lean
lean SelectedOrder.lean
```

These two files use Lean 4.33.1 and its standard library. The inputs are rational endpoints supplied by the analytic and interval certificates. `FinalOrder26.lean` checks the directions of the bounds and their difference of 0.454329938941974452977671 percentage points. `SelectedOrder.lean` checks a separate certificate with endpoints 4.086435528511% and 4.091446474434%, as well as a comparison case in which the bounds overlap.

## First crossing for discriminant −83

Continue from the `lean` directory.

```sh
cd finite
lake exe cache get Mathlib.Data.Nat.Prime.Defs Mathlib.Algebra.BigOperators.Group.Finset.Basic Mathlib.Tactic.ByContra Mathlib.Tactic.Linarith Mathlib.Tactic.Ring
lake build First83
```

The first command invoking Lake downloads dependencies and fetches cached modules for the five imports. The finite proof uses Lean 4.34.1 and mathlib commit `d13f23b723b8a846827a245b89c10fc7d3f11612`.

`First83.firstCrossing` proves that at every integer bound below 2,539 at most one sixth of the primes are represented by $u^2+uv+21v^2$, with integer $u,v$. At 2,539 the exact counts are 62 represented primes and 371 primes in total. This theorem uses finite arithmetic and requires no GRH assumption. To display its axiom report again after a cached build, run `lake env lean -j 1 First83.lean` in this directory.

On the pinned toolchains, `#print axioms` reports `propext`, `Classical.choice` and `Quot.sound` for the endpoint theorems and for `First83.firstCrossing`. The two finite count computations, `First83.beforeCrossing` and `First83.atCrossing`, report only `propext`.
