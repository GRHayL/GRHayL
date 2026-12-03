# GRHayL M1 Neutrino Transport

Development of M1 neutrino transport for [GRHayL](https://github.com/GRHayL/GRHayL).

## Scope

This work adapts the methods and code of THC_M1 to GRHayL's interfaces and develops the M1 transport component. This README covers only the M1 work; it does not claim authorship of GRHayL as a whole or its other capabilities.

## Attribution

The M1 formulation, numerical methods, and original THC_M1 implementation are due to the THC_M1 authors. This component adapts those contributions for use with GRHayL.

If this work is used, please cite:

> D. Radice, S. Bernuzzi, A. Perego, and R. Haas, “A new moment-based general-relativistic neutrino-radiation transport code: Methods and first applications to neutron star mergers,” *Monthly Notices of the Royal Astronomical Society* **512**, 1499–1521 (2022). [doi:10.1093/mnras/stac589](https://doi.org/10.1093/mnras/stac589).

## Development status

- Advection test: completed.
- Pointwise explicit and implicit source updates: exercised.
- Diffusion test: under investigation.
