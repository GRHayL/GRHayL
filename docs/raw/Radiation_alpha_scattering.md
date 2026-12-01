# Optional coherent alpha scattering

Alpha scattering is opt-in. Legacy leakage callers initialize a
`ghl_nrpyleakage_config` with `NRPyLeakage_default_config()`, set
`config.alpha_scattering=true`, and supply a medium with
`use_alpha_scattering=true`, `has_X_a=true` and the actual alpha mass fraction
`X_a`. The default config disables alpha, including when the config pointer is
NULL. Zero-initialized public packets also disable it. A disabled population
requires no abundance input.

The model uses a point spin-zero target with A=4, Z=2 and weak charge
`Qw=8 sin²(theta_W)`. Its transport cross section is
`sigma0 Qw² E²/(24 me²)` and its density is `rho X_a/(4 amu)`.
The total cross section is 3/2 times this transport cross section; the transport
convention is used throughout leakage and M1. This term has no free-nucleon
weak-magnetism factor or heavy-neutrino multiplicity.

Alpha and representative heavy nuclei are independent populations. Enabled
coherent contributions are summed before the existing number/energy FD moment
weighting. The production composition guard validates enabled populations
against the same free-neutron/proton fractions used by the rates. It rejects
additive overcounting above a total mass fraction of `1 + 1e-9` to allow
roundoff in tabulated composition such as LS220. The individual fractions
retain their physical bounds and are used as supplied.

The table-backed M1 provider obtains the EOS alpha fraction at its evaluated
coordinates when that quantity is available. Its scattering-channel selection,
medium opt-in and abundance availability jointly select the alpha contribution.
This fixed-key table backend requires a separately defined alpha fraction;
unavailable table data or invalid composition return an error. No alpha
abundance is inferred. The
kernel bridge carries the selected medium state; plane-parallel evaluation
retains the provider's decision. Alpha abundance and selection participate in
provider and spectral-opacity cache identity; EOS mutation still follows the
host-owned `eos_generation` contract.

Point-alpha and heavy-nucleus scattering both use energy-squared kernels.
The transported closure scales their contributions with the stored grey
scattering opacity.
Finite-size form factors, correlations, recoil, breakup, other light clusters
and multilinear alpha-fraction interpolation are outside this model.

Elastic scattering produces no intrinsic comoving neutrino-number, lepton or
thermal-energy source. Existing covariant momentum exchange can transfer
Eulerian energy in moving material. Forward leakage emission is not changed
by adding alpha, although diffusion suppression changes at finite optical depth.

Public structs have appended fields. Rebuild the library and all consumers
together; old prebuilt consumers are not ABI compatible. Initialize packets
before use and carry the same interaction selection through opacity, source,
luminosity and transport stages.

References: [Burrows, Reddy and Thompson](https://arxiv.org/pdf/astro-ph/0404432),
Eq. 32 with transport angular weighting;
[StellarCollapse EOS conventions](https://stellarcollapse.org/equationofstate.html).
