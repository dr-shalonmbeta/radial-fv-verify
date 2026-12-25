# radial-fv-verify

A small header-only C++17 finite-volume solver for radial flow and transient conduction, built to be checked against exact solutions.

## What it does

- Planar and cylindrical geometry on one uniform grid
- Resistances in series at cell faces, so abrupt permeability changes keep the correct flux
- Backward Euler and Crank-Nicolson time stepping

## Verification

`make test` checks the solver against independent results:

| Check | Result |
|---|---|
| Two-zone steady radial flow, largest error (pressures 100 to 200) | 1.0e-10 |
| Crank-Nicolson order of accuracy (expected 2) | 1.997 |
| Backward Euler order of accuracy (expected 1) | 0.985 |
| Heat lost through the ends against change in stored heat | 2e-13 |
| Step cooling against its Fourier series | 3.5e-5 |

`make example` shows how a low-permeability zone around a well reduces its flow.

## Run

Needs `make` and a C++17 compiler.

```bash
make test
make example
```

## Limits

One dimension, linear equations and fixed boundary values. A jump in permeability must sit on a cell face.

## Licence

MIT
