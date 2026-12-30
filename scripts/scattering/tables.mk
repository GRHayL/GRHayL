# Standalone GRHayL and GRHayLib use the same private scattering headers.
SCATTERING := $(dir $(realpath $(lastword $(MAKEFILE_LIST))))
SCATTERING_ROOT := $(abspath $(SCATTERING)../..)
NEPS_DATA := $(SCATTERING_ROOT)/GRHayL/Radiation/Neutrinos/neps
PREPARED_TABLES := $(SCATTERING)headers
PREPARE_TABLES := $(SCATTERING)prepare_tables.py
TABLE_DIGESTS := $(SCATTERING)headers.sha256
NRPYL_COHERENT := $(NRPYL_INCLUDE)/ghl_nrpyl_coherent.h
NRPYL_RECOIL := $(addprefix $(NRPYL_INCLUDE)/ghl_nrpyl_,recoil.h cold.h cold_degenerate.h warm_extended.h warm_material.h)
NEPS_TABLE := $(NRPYL_INCLUDE)/ghl_m1_neutrino_inelastic_table.h

.PHONY: scattering-headers prepare-tables
scattering-headers: $(NEPS_TABLE) $(NRPYL_COHERENT) $(NRPYL_RECOIL)

# Prepared sources need no Python. Explicit NRPyLeakage inputs take precedence.
ifneq ($(wildcard $(PREPARED_TABLES)/*.h),)
PREPARED_HEADERS := $(NEPS_TABLE)
ifndef GHL_NRPYLEAKAGE_TABLES
PREPARED_HEADERS += $(NRPYL_COHERENT) $(NRPYL_RECOIL)
endif
$(PREPARED_HEADERS): $(NRPYL_INCLUDE)/%.h: $(PREPARED_TABLES)/%.h $(TABLE_DIGESTS)
	@cd "$(PREPARED_TABLES)" && { \
	  if command -v sha256sum >/dev/null; then sha256sum "$(@F)"; else shasum -a 256 "$(@F)"; fi; \
	} | grep -Fxf "$(TABLE_DIGESTS)" >/dev/null || { echo "Invalid prepared header $(@F)" >&2; exit 1; }
	@mkdir -p "$(@D)"
	cp "$<" "$@"
else
$(NEPS_TABLE): $(PREPARE_TABLES) $(TABLE_DIGESTS) $(NEPS_DATA)/manifest.json \
               $(addprefix $(NEPS_DATA)/,heavy.f32.xz maps.f64.xz electron.u16.xz)
	python3 "$(PREPARE_TABLES)" --table neps --output "$(@D)"
endif

GHL_NRPYLEAKAGE_TABLES ?= $(SCATTERING)nrpyleakage
ifeq ($(filter $(NRPYL_COHERENT),$(PREPARED_HEADERS)),)
$(NRPYL_COHERENT) $(NRPYL_RECOIL): $(NRPYL_INCLUDE)/ghl_nrpyl_%.h: $(GHL_NRPYLEAKAGE_TABLES)/%.f32.xz \
                                  $(PREPARE_TABLES) $(TABLE_DIGESTS) $(SCATTERING_ROOT)/GRHayL/Neutrinos/NRPyLeakage/scattering.json
	python3 "$(PREPARE_TABLES)" --table "$*" --data "$(GHL_NRPYLEAKAGE_TABLES)" --output "$(@D)"

$(GHL_NRPYLEAKAGE_TABLES)/%.f32.xz:
	@echo "Missing $@. Run make prepare-tables or use a local bundle. See tools/scattering/README.md." >&2
	@exit 1
endif

prepare-tables:
	python3 "$(SCATTERING_ROOT)/tools/scattering/generate_scattering_tables.py" --output "$(GHL_NRPYLEAKAGE_TABLES)" $(NRPYL_PREPARE_FLAGS)
