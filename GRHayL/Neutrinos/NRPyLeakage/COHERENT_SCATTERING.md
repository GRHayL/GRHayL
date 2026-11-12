# Coherent elastic heavy-nucleus scattering

The three `_with_medium` leakage entry points accept
`ghl_nrpyleakage_medium.use_coherent_scattering`. Zero initialization and the
historical entry points leave it disabled. Enabled pointwise callers supply
`has_X_h`, `X_h`, and, when `X_h>0`, `has_Abar`, `has_Zbar`, `Abar`, `Zbar`.
These must come from the same EOS state as the free-nucleon fractions.
Missing information returns `ghl_error_nrpyleakage_medium_unavailable`;
invalid or overcounted composition returns `ghl_error_nrpyleakage_medium_invalid`.
An exactly zero nuclear mass fraction does not require a defined nucleus.

`NRPyLeakage_coherent_scattering.h` owns the sole implementation. The installed
header is linked to that definition in the source tree and copied on installation.
It returns `C_h = (rho/m_u) X_h Qw² sigma0/(24 Abar me²)` in cm^-1 MeV^-2,
where `Qw=Abar-(2-4 sin²theta_W) Zbar`. Opacities use
`C_h T² F4/F2` for number and `C_h T² F5/F3` for energy. They are transport
opacities: integrating the vector angular kernel with `1-cos(theta)` gives
two thirds of its total cross section. Heavy-flavor opacity has no factor four.

The M1 adapter consumes this same helper. Its table-backed provider reads
`Xh/Abar/Zbar` at the actual evaluated EOS state when the flag and existing
scattering channel mask are enabled. Explicit nuclear values in the provider
context are ignored; direct raw/backend callers supply them explicitly.
The enable flag participates in cache provenance, and EOS changes require
advancing the existing EOS generation. Spectral metadata keeps nuclear and
nucleon weights separate, so nucleon weak-magnetism factors do not affect nuclei.

Free-neutron/proton scattering is unchanged and uses only free EOS fractions.
The added channel changes neither free emission nor absorption or lepton exchange.
Leakage effective cooling and luminosity can change indirectly through the
scattering opacity and recomputed optical depths. M1 gains momentum exchange;
elastic scattering preserves comoving energy and neutrino number.

The local `nuX_WeakRates` reference instead uses neutron-only charge `A-Z`
and total-cross-section normalization `/16`. That native difference is retained
in comparisons, not hidden by a numerical tolerance. The new term uses the full
nuclear weak charge and the transport convention of the other scattering terms.

This analytical representative-nucleus model neglects nuclear form factors,
ion correlations, axial nuclear response and recoil/inelastic redistribution.
It is most useful in nuclei-rich matter where coherence remains valid;
it is not a precision high-energy or strongly correlated ion model.
