# Applied Mathematics and Computational Modelling

## MATLAB collocation solver

**Main file:** `Collocation_PhD_Ndede.m`

This MATLAB program implements a coupled nonlinear boundary-value problem as
eleven first-order ordinary differential equations and solves it with
MATLAB's `bvp4c` collocation solver.

### Research methods represented

- Numerical solution of nonlinear boundary-value problems
- Collocation method using MATLAB `bvp4c`
- Coupled momentum, energy, concentration and magnetic-induction profiles
- Parametric study of the Brownian diffusion parameter (`Nb`)
- Post-processing of skin-friction, Nusselt and Sherwood quantities

### Requirements

- MATLAB with the `bvp4c` function (MATLAB ODE suite)
- No additional toolbox is intentionally required by this script

### Running the code

1. Download `Collocation_PhD_Ndede.m`.
2. Open MATLAB and set the Current Folder to the directory containing the file.
3. Run:

```matlab
Collocation_PhD_Ndede
```

The script generates four profile figures and prints the calculated
engineering quantities in the MATLAB Command Window.

### Important verification notes

This is a cleaned transcription of the code supplied in the research appendix.
It is not yet independently validated against the governing equations,
derivation, thesis results, or published numerical tables. Before using it as
a reproducibility package or presenting its outputs as verified:

1. Confirm the definitions and intended values of all model parameters,
   especially `N`, `D`, `R`, `B0`, and `epsilon`.
2. The supplied appendix assigned `R` twice (0.3 and then 0.1). This version
   uses 0.1, the last assigned value in the supplied code.
3. The supplied mesh begins at eta = 0.01, although the boundary-condition
   comments refer to eta = 0. The equations contain terms divided by eta,
   so the singular endpoint is not evaluated directly. Confirm that this
   truncated computational domain is intended.
4. Confirm that the endpoint conditions correspond to eta = 0.01 and eta = 1.
5. Confirm the physical definitions and evaluation locations/sign conventions
   for `CfRe`, `Nu`, and `Sh`. The original code extracts values at `end-1`;
   this convention has been retained pending verification.
6. Inspect the magnetic-induction equation, particularly the repeated
   `y(10)` term in `(y(10) + 2*B0/eta + y(10))`, against the thesis equation.
7. Conduct mesh-refinement and tolerance studies and compare the results with
   benchmark or published values.

### Suggested repository structure

```text
Applied-Mathematics-and-Computational-Modelling/
├── README.md
├── MATLAB/
│   └── Collocation_PhD_Ndede.m
├── Python/
│   └── (add independently checked Python implementations here)
└── Results/
    └── (add reproducible figures or tables here)
```

### Attribution

Author: Dr. Charles Otieno Ndede

The code should be accompanied by the relevant thesis or publication citation
when redistributed or reused. Add the appropriate licence only after checking
the applicable university, publisher, and co-author requirements.
