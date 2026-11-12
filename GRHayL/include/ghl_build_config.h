#ifndef GHL_BUILD_CONFIG_H_
#define GHL_BUILD_CONFIG_H_

/*
 * Source-tree fallback for direct builds that do not run configure.
 * Configured builds and installed libraries replace this with the generated
 * header carrying their selected values. Direct builds may still set the
 * NRPyLeakage feature macros consistently across their translation units.
 */
#define GHL_BUILD_CONFIG_CONFIGURED 0

#ifndef NRPyLeakage_enable_weak_magnetism_ab
#define NRPyLeakage_enable_weak_magnetism_ab 0
#endif
#ifndef NRPyLeakage_enable_weak_magnetism_sc
#define NRPyLeakage_enable_weak_magnetism_sc 0
#endif
#ifndef NRPyLeakage_enable_charged_lepton_mass
#define NRPyLeakage_enable_charged_lepton_mass 0
#endif

#endif
