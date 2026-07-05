# GBTSM source implementation

This repository contains the OpenFOAM source files used to implement the Gradient-Based
Thermal Stratification Model (GBTSM) correction for the coefficient \(C_{\varepsilon3}\)
in the \(k\)-\(\varepsilon\) turbulence model.

## Files

- `src/myNewBuoyancyTurbSource/myNewBuoyancyTurbSource.C`: source implementation.
- `src/myNewBuoyancyTurbSource/myNewBuoyancyTurbSource.H`: class declaration.
- `src/myNewBuoyancyTurbSource/myNewBuoyancyTurbSourceTemplates.C`: templated source-term contributions.

## Notes

The calibration coefficients are not computed by this source code. They were obtained from
an external fitting procedure and must be prescribed as fixed model parameters according to
the calibrated GBTSM formulation.

Only the source implementation of the GBTSM correction is provided in this repository.
