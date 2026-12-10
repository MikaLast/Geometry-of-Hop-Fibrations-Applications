# Maple computations for Geometry of Hopf Fibrations

This directory contains the computational supplement to Kateryna Chekhovskaia’s master’s thesis, *Geometry of Hopf Fibrations*. The scripts use an adapted orthonormal frame to compute the squared norm of O’Neill’s tensor T, sectional curvatures, and the diagonal values of the Ricci tensor for deformed metrics on the total space.

## Files

| Hopf fibration | Maple script | Recorded output |
| --- | --- | --- |
| Complex (S³ over S²) | [hopf-complex.mpl](hopf-complex.mpl) | [hopf-complex-output.txt](hopf-complex-output.txt) |
| Quaternionic (S⁷ over S⁴) | [hopf-quaternionic.mpl](hopf-quaternionic.mpl) | [hopf-quaternionic-output.txt](hopf-quaternionic-output.txt) |

## Reproduce the runs

The recorded outputs were generated with **Maple 2026.2**. With command-line Maple (`cmaple`) on your `PATH`, run these commands from the directory containing the scripts.

```
cmaple -q hopf-complex.mpl
cmaple -q hopf-quaternionic.mpl
```

Each script prints its calculations and six `PASS:` lines. The quaternionic symbolic calculations can take several minutes.

## Checks included

Both scripts check the initial Hopf frame and submersion, the round metric, Berger scaling, variable fibre scaling, and constant shifts. The sixth case is a nonconstant periodic potential on S³ and an off-diagonal deformation on S⁷. The corresponding output files contain the full results.
