#define _GNU_SOURCE

#include "cpmdc.h"

#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef int (*cpmdc_available_fn)(void);
typedef const char *(*cpmdc_version_fn)(void);
typedef void (*cpmdc_finalize_fn)(void);
typedef size_t (*cpmdc_feature_count_fn)(void);
typedef const CPMDCFeatureEntry *(*cpmdc_feature_table_fn)(void);
typedef const CPMDCFeatureEntry *(*cpmdc_feature_find_fn)(const char *);

/* 1 only when this binary is the OpenCPMD link. The reference build is 0. */
#if defined(CPMDC_HAS_CPMD)
#define CPMDC_AVAILABLE_WHEN_LINKED 1
#else
#define CPMDC_AVAILABLE_WHEN_LINKED 0
#endif

static void *required_symbol(void *handle, const char *name) {
  dlerror();
  void *sym = dlsym(handle, name);
  const char *err = dlerror();
  if (err != NULL || sym == NULL) {
    fprintf(stderr, "missing symbol %s: %s\n", name, err ? err : "null");
    return NULL;
  }
  return sym;
}

#define LOAD_REQUIRED_FUNCTION(handle, name, type)                             \
  ((type)required_symbol((handle), (name)))

static const char *const required_abi_symbols[] = {
    "cpmdc_params_method",
    "cpmdc_set_params",
    "cpmdc_energy_gradient",
    "cpmdc_energy",
    "cpmdc_energy_forces",
    "cpmdc_hessian",
    "cpmdc_dipole",
    "cpmdc_polarizability",
    "cpmdc_stress",
    "cpmdc_bind_calculator",
    "cpmdc_adopt_calculator_comm",
    "cpmdc_adopted_comm",
    "cpmdc_session_create",
    "cpmdc_session_set_params",
    "cpmdc_session_set_constant_cutoff",
    "cpmdc_session_set_external_charges",
    "cpmdc_session_last_external_charge_forces",
    "cpmdc_session_reset_topology",
    "cpmdc_session_destroy",
    "cpmdc_session_select_orbitals",
    "cpmdc_session_copy_orbitals",
    "cpmdc_session_energy_gradient",
    "cpmdc_session_energy",
    "cpmdc_session_energy_forces",
    "cpmdc_session_hessian",
    "cpmdc_session_dipole",
    "cpmdc_session_polarizability",
    "cpmdc_session_stress",
    "cpmdc_last_energy_components",
    "cpmdc_last_property_snapshot",
    "cpmdc_last_gradient",
    "cpmdc_last_dipole",
    "cpmdc_last_charges",
    "cpmdc_last_stress",
    "cpmdc_last_rank_spread",
    "cpmdc_last_md_trajectory_row",
    "cpmdc_last_multi_state_energies",
    "cpmdc_last_charge_integrals",
    "cpmdc_session_last_energy_components",
    "cpmdc_session_last_charge_integrals",
    "cpmdc_session_last_multi_state_energies",
    "cpmdc_session_last_md_trajectory_row",
    "cpmdc_session_last_property_snapshot",
    "cpmdc_session_last_gradient",
    "cpmdc_session_last_dipole",
    "cpmdc_session_last_charges",
    "cpmdc_session_last_stress",
    "cpmdc_session_clear_result_cache",
    "cpmdc_session_last_result_reused",
    "cpmdc_last_wavefunction_optimiser",
    "cpmdc_session_last_wavefunction_optimiser",
    "cpmdc_session_calculate_energy",
    "cpmdc_session_calculate_forces",
    "cpmdc_session_calculate_gradient",
    "cpmdc_session_calculate_result",
    "cpmdc_session_calculate_energy_result",
    "cpmdc_session_calculate_forces_result",
    "cpmdc_session_calculate_gradient_result",
    "cpmdc_session_calculate_dipole_result",
    "cpmdc_session_calculate_stress_result",
    "cpmdc_session_calculate_hessian_result",
    "cpmdc_session_calculate_polarizability_result",
    "cpmdc_session_calculate_au",
    "cpmdc_calculate_result",
    "cpmdc_calculate_result_from_config",
    "cpmdc_potential_result_size_for_force_input",
    "cpmdc_hessian_result_size_for_force_input",
    "cpmdc_energy_result_size_for_force_input",
    "cpmdc_forces_result_size_for_force_input",
    "cpmdc_gradient_result_size_for_force_input",
    "cpmdc_dipole_result_size_for_force_input",
    "cpmdc_polarizability_result_size_for_force_input",
    "cpmdc_stress_result_size_for_force_input",
    "cpmdc_capabilities_result",
    "cpmdc_version",
    "cpmdc_abi_version",
    "cpmdc_configure",
    "cpmdc_session_create_from_config",
    "cpmdc_session_configure",
    "cpmdc_last_error",
    "cpmdc_last_error_code",
    "cpmdc_available",
    "cpmdc_finalize",
    "cpmdc_feature_count",
    "cpmdc_feature_table",
    "cpmdc_feature_find",
    "cpmdc_xlbomd_classify",
    "cpmdc_xlbomd_clear_key",
    "cpmdc_xlbomd_coefficients",
    "cpmdc_xlbomd_configured_order",
    "cpmdc_xlbomd_observe",
    "cpmdc_xlbomd_propagate",
    "cpmdc_session_xlbomd_last",
    "cpmdc_session_xlbomd_export",
    "cpmdc_session_xlbomd_import",
};

/* Internal glue from each kind of source: C in libcpmdc, Fortran BIND(C) in
 * libcpmdc, and Fortran BIND(C) in a static archive linked into it. */
static const char *const hidden_symbols[] = {
    "cpmdc_params_render_input_deck",
    "cpmdc_stop_arm",
    "cpmdc_note_stop",
    "cpmdc_embed_init",
    "cpmdc_embed_energy_grad",
    "cpmdc_embed_apply_params",
};

int main(int argc, char **argv) {
  if (argc != 2) {
    fprintf(stderr, "usage: %s /path/to/libcpmdc.so\n", argv[0]);
    return 1;
  }

  void *handle = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
  if (handle == NULL) {
    fprintf(stderr, "dlopen failed for %s: %s\n", argv[1], dlerror());
    return 1;
  }

  for (size_t i = 0;
       i < sizeof(required_abi_symbols) / sizeof(required_abi_symbols[0]);
       ++i) {
    if (required_symbol(handle, required_abi_symbols[i]) == NULL) {
      dlclose(handle);
      return 1;
    }
  }
  for (size_t i = 0; i < sizeof(hidden_symbols) / sizeof(hidden_symbols[0]);
       ++i) {
    if (dlsym(handle, hidden_symbols[i]) != NULL) {
      fprintf(stderr, "internal symbol %s is exported\n", hidden_symbols[i]);
      dlclose(handle);
      return 1;
    }
  }

#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"
#endif
  cpmdc_version_fn version = LOAD_REQUIRED_FUNCTION(
      handle, "cpmdc_version", cpmdc_version_fn);
  cpmdc_available_fn available = LOAD_REQUIRED_FUNCTION(
      handle, "cpmdc_available", cpmdc_available_fn);
  cpmdc_finalize_fn finalize = LOAD_REQUIRED_FUNCTION(
      handle, "cpmdc_finalize", cpmdc_finalize_fn);
  cpmdc_feature_count_fn feature_count = LOAD_REQUIRED_FUNCTION(
      handle, "cpmdc_feature_count", cpmdc_feature_count_fn);
  cpmdc_feature_table_fn feature_table = LOAD_REQUIRED_FUNCTION(
      handle, "cpmdc_feature_table", cpmdc_feature_table_fn);
  cpmdc_feature_find_fn feature_find = LOAD_REQUIRED_FUNCTION(
      handle, "cpmdc_feature_find", cpmdc_feature_find_fn);
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
  if (version == NULL || available == NULL || finalize == NULL ||
      feature_count == NULL || feature_table == NULL || feature_find == NULL) {
    dlclose(handle);
    return 1;
  }
  const CPMDCFeatureEntry *feature =
      feature_find("abi.cpmdc_session_calculate_result");
  if (feature_count() == 0 || feature_table() == NULL || feature == NULL ||
      feature->kind != CPMDC_FEATURE_ABI || feature->embed_applicable != 1) {
    fprintf(stderr, "shared cpmdc feature discovery is incomplete\n");
    dlclose(handle);
    return 1;
  }

  const char *ver = version();
  if (ver == NULL || strstr(ver, "cpmdc/") == NULL) {
    fprintf(stderr, "unexpected cpmdc version: %s\n", ver ? ver : "(null)");
    dlclose(handle);
    return 1;
  }
  int ready = available();
  if (ready != CPMDC_AVAILABLE_WHEN_LINKED) {
    fprintf(stderr, "cpmdc_available() returned %d\n", ready);
    dlclose(handle);
    return 1;
  }
  finalize();
  if (available() != 0) {
    fprintf(stderr, "cpmdc_finalize did not mark runtime unavailable\n");
    dlclose(handle);
    return 1;
  }

#ifdef __linux__
  /* Keep libibverbs mapped if another dependency already loaded it. */
  (void)dlopen("libibverbs.so.1", RTLD_NOW | RTLD_NOLOAD | RTLD_NODELETE);
  dlclose(handle);
#else
  dlclose(handle);
#endif
  return 0;
}
