#ifndef GHL_BUILD_CONFIG_H_
#define GHL_BUILD_CONFIG_H_

/*
 * Source-tree fallback for direct builds that do not run configure.
 * Configured builds and installed libraries replace this with the generated
 * header carrying their selected values. Direct builds may still set the
 * NRPyLeakage feature macros consistently across their translation units.
 */
#define GHL_BUILD_CONFIG_CONFIGURED 0

#ifndef NRPyLeakage_enable_nc_recoil_form_factors
#define NRPyLeakage_enable_nc_recoil_form_factors 1
#endif

#endif
