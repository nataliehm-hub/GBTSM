# GBTSM — Gradient-Based Thermal Stratification Model

This repository contains the OpenFOAM source implementation of the **Gradient-Based Thermal Stratification Model (GBTSM)**, a locally varying buoyancy correction for the standard $k$–$\varepsilon$ turbulence model under thermally stratified atmospheric conditions.

## Source files

- `src/gbtsm/gbtsm.C` — source implementation and runtime registration.
- `src/gbtsm/gbtsm.H` — class declaration.
- `src/gbtsm/gbtsmTemplates.C` — templated contributions to the transport equations.

The OpenFOAM runtime-selectable option type is `gbtsm`.

## Model and calibration

The GBTSM uses local thermal and turbulence quantities to calculate a correction to the buoyancy contribution in the dissipation-rate equation.

The parameters `A`, `Bdelta`, and `P` are **not estimated by the C++ code**. They are determined separately by fitting the analytical response of the model. Their values depend on the adopted calibration.

## Example `fvOptions` configuration

The example below illustrates how to select the source in an OpenFOAM.com/ESI-style case using `fvOptions` (e.g., v2412). It uses the **moderately stable horizontal-homogeneity coefficient set**, associated with the inlet condition $L = 152.4$ m. It is **not** a universal coefficient set.

In `constant/fvOptions` (or `system/fvOptions`, depending on the case), add:

```foam
gbtsmSource
{
    type            gbtsm;
    active          yes;

    gbtsmCoeffs
    {
        selectionMode   all;

        // Externally calibrated GBTSM coefficients:
        A               5.5049;
        Bdelta          137.90;
        P               0.3793;

        // Reference temperature (K):
        Tref            298.15;

        // Physical and numerical constants:
        beta            3.3e-3;   // 1/K
        Cp              1006.43;  // J/(kg K)
        Prt             0.85;
        kappa           0.4186;

        // Optional output of local diagnostics:
        writeDiagnostics false;
    }
}
```

### Loading the library

Once the source has been **compiled successfully** as `libgbtsm.so`, load it in `system/controlDict`:

```foam
libs
(
    "libgbtsm.so"
);
```

The library name must match the output configured in `Make/files`. **Compilation instructions are not included here** because the original `Make/files` and `Make/options` were not supplied with the three source files.

### Notes before running

- Select `A`, `Bdelta` and `P` for the **intended calibration**. Do not reuse the example values for unrelated stability conditions without justification.
- The implementation expects fields such as `U`, `T` and `nut`, as well as access to the turbulence model and gravitational acceleration. Compatibility depends on the solver and OpenFOAM version.
- `Tref` is a required dictionary entry in the current code. The value above is an example matching the reference-temperature scale of the illustrated setup.
- `beta`, `Cp`, `Prt` and `kappa` have the shown defaults in the supplied C++ source. `writeDiagnostics` is optional.
- The `type` entry and matching coefficient block are **`gbtsm`** and **`gbtsmCoeffs`**; the former names `myNewBuoyancyTurbSource` and `myNewBuoyancyTurbSourceCoeffs` are no longer valid after renaming the class.

## Reproducibility and validation status

These files were structurally renamed from `myNewBuoyancyTurbSource` to `gbtsm`. The renaming did not intentionally change the equations, source-term assembly, defaults or calibration parameters.

**Important:** This version has not yet been compiled and tested in the target OpenFOAM installation after renaming. The consistency of the implicit epsilon source with the $C_{\varepsilon1}$ factor in the submitted manuscript also remains to be checked against the exact executable used for the reported simulations. Do not describe this renamed package as numerically validated until those checks are complete.

For a reproducible release, include the tested OpenFOAM version, `Make/files`, `Make/options`, and a minimal verified example case.

## Research

For the theoretical formulation, calibration and validation results, see the corresponding GBTSM manuscript and dissertation.
