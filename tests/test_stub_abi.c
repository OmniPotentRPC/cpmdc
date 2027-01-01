#include "cpmdc.h"

#include <stdint.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stddef.h>
#include <string.h>

#include <cmocka.h>

static const char *const required_abi_features[] = {
    "abi.cpmdc_params_method",
    "abi.cpmdc_set_params",
    "abi.cpmdc_energy_gradient",
    "abi.cpmdc_energy",
    "abi.cpmdc_energy_forces",
    "abi.cpmdc_hessian",
    "abi.cpmdc_dipole",
    "abi.cpmdc_polarizability",
    "abi.cpmdc_stress",
    "abi.cpmdc_bind_calculator",
    "abi.cpmdc_adopt_calculator_comm",
    "abi.cpmdc_adopted_comm",
    "abi.cpmdc_session_create",
    "abi.cpmdc_session_set_params",
    "abi.cpmdc_session_set_constant_cutoff",
    "abi.cpmdc_session_set_external_charges",
    "abi.cpmdc_session_last_external_charge_forces",
    "abi.cpmdc_session_reset_topology",
    "abi.cpmdc_session_destroy",
    "abi.cpmdc_session_select_orbitals",
    "abi.cpmdc_session_copy_orbitals",
    "abi.cpmdc_session_energy_gradient",
    "abi.cpmdc_session_energy",
    "abi.cpmdc_session_energy_forces",
    "abi.cpmdc_session_hessian",
    "abi.cpmdc_session_dipole",
    "abi.cpmdc_session_polarizability",
    "abi.cpmdc_session_stress",
    "abi.cpmdc_last_energy_components",
    "abi.cpmdc_last_property_snapshot",
    "abi.cpmdc_last_gradient",
    "abi.cpmdc_last_dipole",
    "abi.cpmdc_last_stress",
    "abi.cpmdc_last_rank_spread",
    "abi.cpmdc_last_md_trajectory_row",
    "abi.cpmdc_last_multi_state_energies",
    "abi.cpmdc_last_charge_integrals",
    "abi.cpmdc_session_last_energy_components",
    "abi.cpmdc_session_last_charge_integrals",
    "abi.cpmdc_session_last_multi_state_energies",
    "abi.cpmdc_session_last_md_trajectory_row",
    "abi.cpmdc_session_last_property_snapshot",
    "abi.cpmdc_session_last_gradient",
    "abi.cpmdc_session_last_dipole",
    "abi.cpmdc_last_charges",
    "abi.cpmdc_session_last_charges",
    "abi.cpmdc_session_last_stress",
    "abi.cpmdc_session_clear_result_cache",
    "abi.cpmdc_session_last_result_reused",
    "abi.cpmdc_last_wavefunction_optimiser",
    "abi.cpmdc_session_last_wavefunction_optimiser",
    "abi.cpmdc_session_calculate_energy",
    "abi.cpmdc_session_calculate_forces",
    "abi.cpmdc_session_calculate_gradient",
    "abi.cpmdc_session_calculate_result",
    "abi.cpmdc_session_calculate_energy_result",
    "abi.cpmdc_session_calculate_forces_result",
    "abi.cpmdc_session_calculate_gradient_result",
    "abi.cpmdc_session_calculate_dipole_result",
    "abi.cpmdc_session_calculate_stress_result",
    "abi.cpmdc_session_calculate_hessian_result",
    "abi.cpmdc_session_calculate_polarizability_result",
    "abi.cpmdc_session_calculate_au",
    "abi.cpmdc_calculate_result",
    "abi.cpmdc_calculate_result_from_config",
    "abi.cpmdc_potential_result_size_for_force_input",
    "abi.cpmdc_hessian_result_size_for_force_input",
    "abi.cpmdc_energy_result_size_for_force_input",
    "abi.cpmdc_forces_result_size_for_force_input",
    "abi.cpmdc_gradient_result_size_for_force_input",
    "abi.cpmdc_dipole_result_size_for_force_input",
    "abi.cpmdc_polarizability_result_size_for_force_input",
    "abi.cpmdc_stress_result_size_for_force_input",
    "abi.cpmdc_capabilities_result",
    "abi.cpmdc_version",
    "abi.cpmdc_abi_version",
    "abi.cpmdc_configure",
    "abi.cpmdc_session_create_from_config",
    "abi.cpmdc_session_configure",
    "abi.cpmdc_last_error",
    "abi.cpmdc_last_error_code",
    "abi.cpmdc_available",
    "abi.cpmdc_finalize",
    "abi.cpmdc_feature_count",
    "abi.cpmdc_feature_table",
    "abi.cpmdc_feature_find",
    "abi.cpmdc_xlbomd_classify",
    "abi.cpmdc_xlbomd_clear_key",
    "abi.cpmdc_xlbomd_coefficients",
    "abi.cpmdc_xlbomd_configured_order",
    "abi.cpmdc_xlbomd_observe",
    "abi.cpmdc_xlbomd_propagate",
    "abi.cpmdc_session_xlbomd_last",
    "abi.cpmdc_session_xlbomd_export",
    "abi.cpmdc_session_xlbomd_import",
};

static void test_stub_reports_unavailable(void **state) {
  (void)state;
  assert_int_equal(cpmdc_available(), 0);
  const char *version = cpmdc_version();
  assert_non_null(version);
  assert_non_null(strstr(version, "stub"));
  assert_int_equal(cpmdc_abi_version(), CPMDC_ABI_VERSION);
  assert_int_not_equal(cpmdc_configure(NULL, 0), 0);
  assert_non_null(cpmdc_last_error());
  assert_non_null(strstr(cpmdc_last_error(), "stub"));
  assert_null(cpmdc_session_create_from_config(NULL, 0));
  assert_int_not_equal(cpmdc_session_configure(NULL, NULL, 0), 0);
  assert_int_not_equal(cpmdc_params_method(NULL, 0, NULL), 0);
  assert_int_not_equal(cpmdc_set_params(NULL, 0), 0);
  CPMDCResult energy_result = cpmdc_energy(0, NULL, NULL, NULL, 0);
  assert_int_equal(energy_result.ok, 0);
  CPMDCResult result = cpmdc_energy_gradient(0, NULL, NULL, NULL, 0, NULL);
  assert_int_equal(result.ok, 0);
  CPMDCResult forces_result = cpmdc_energy_forces(0, NULL, NULL, NULL, 0, NULL);
  assert_int_equal(forces_result.ok, 0);
  assert_int_equal(cpmdc_hessian(0, NULL, NULL, NULL, NULL, 0, NULL).ok, 0);
  assert_int_equal(cpmdc_dipole(0, NULL, NULL, NULL, NULL, 0, NULL).ok, 0);
  assert_int_equal(cpmdc_polarizability(0, NULL, NULL, NULL, NULL, 0, NULL).ok,
                   0);
  assert_int_equal(cpmdc_stress(0, NULL, NULL, NULL, NULL, 0, NULL).ok, 0);
  assert_int_equal(cpmdc_bind_calculator(1), -1);
  assert_int_equal(cpmdc_adopt_calculator_comm(NULL, 0, 1), -1);
  assert_int_equal(cpmdc_adopted_comm(NULL, 0), -1);
  assert_null(cpmdc_session_create(NULL, 0));
  assert_int_not_equal(cpmdc_session_set_params(NULL, NULL, 0), 0);
  assert_int_not_equal(
      cpmdc_session_set_external_charges(NULL, 0, NULL, NULL, NULL), 0);
  assert_int_not_equal(
      cpmdc_session_last_external_charge_forces(NULL, NULL, 0), 0);
  assert_int_equal(cpmdc_session_reset_topology(NULL), -1);
  (void)cpmdc_last_error_code();
  cpmdc_session_destroy(NULL);
  assert_int_equal(cpmdc_session_select_orbitals(NULL, 0), -1);
  assert_int_equal(cpmdc_session_copy_orbitals(NULL, 0, 1), -1);
  CPMDCResult session_energy = cpmdc_session_energy(NULL, 0, NULL, NULL);
  assert_int_equal(session_energy.ok, 0);
  CPMDCResult session_gradient =
      cpmdc_session_energy_gradient(NULL, 0, NULL, NULL, NULL);
  assert_int_equal(session_gradient.ok, 0);
  CPMDCResult session_forces =
      cpmdc_session_energy_forces(NULL, 0, NULL, NULL, NULL);
  assert_int_equal(session_forces.ok, 0);
  assert_int_equal(cpmdc_session_calculate_energy(NULL, NULL, 0).ok, 0);
  CPMDCResult session_step =
      cpmdc_session_calculate_forces(NULL, NULL, 0, NULL, 0);
  assert_int_equal(session_step.ok, 0);
  assert_int_equal(cpmdc_session_calculate_gradient(NULL, NULL, 0, NULL, 0).ok,
                   0);
  CPMDCResult session_result =
      cpmdc_session_calculate_result(NULL, NULL, 0, NULL, 0, NULL);
  assert_int_equal(session_result.ok, 0);
  assert_int_equal(
      cpmdc_session_calculate_energy_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  assert_int_equal(
      cpmdc_session_calculate_forces_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  assert_int_equal(
      cpmdc_session_calculate_gradient_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  assert_int_equal(
      cpmdc_session_calculate_dipole_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  assert_int_equal(
      cpmdc_session_calculate_stress_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  assert_int_equal(
      cpmdc_session_calculate_au(NULL, 0, NULL, NULL, NULL, NULL, NULL, NULL),
      -1);
  CPMDCResult one_shot =
      cpmdc_calculate_result(NULL, 0, NULL, 0, NULL, 0, NULL);
  assert_int_equal(one_shot.ok, 0);
  CPMDCResult one_shot_config =
      cpmdc_calculate_result_from_config(NULL, 0, NULL, 0, NULL, 0, NULL);
  assert_int_equal(one_shot_config.ok, 0);
  assert_int_equal(cpmdc_potential_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_hessian_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_energy_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_forces_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_gradient_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_dipole_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_polarizability_result_size_for_force_input(NULL, 0),
                   0);
  assert_int_equal(cpmdc_stress_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_session_hessian(NULL, 0, NULL, NULL, NULL, NULL).ok,
                   0);
  assert_int_equal(cpmdc_session_dipole(NULL, 0, NULL, NULL, NULL, NULL).ok, 0);
  assert_int_equal(
      cpmdc_session_polarizability(NULL, 0, NULL, NULL, NULL, NULL).ok, 0);
  assert_int_equal(cpmdc_session_stress(NULL, 0, NULL, NULL, NULL, NULL).ok, 0);
  assert_int_equal(
      cpmdc_session_calculate_hessian_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  assert_int_equal(
      cpmdc_session_calculate_polarizability_result(NULL, NULL, 0, NULL, 0,
                                                    NULL)
          .ok,
      0);
  CPMDCEnergyComponents components;
  memset(&components, 0xab, sizeof(components));
  assert_int_equal(cpmdc_last_energy_components(&components), -1);
  assert_int_equal(components.valid, 0);
  assert_true(components.etot == 0.0);
  CPMDCRankSpread spread;
  memset(&spread, 0xab, sizeof(spread));
  assert_int_equal(cpmdc_last_rank_spread(&spread), -1);
  assert_int_equal(spread.valid, 0);
  const CPMDCFeatureEntry *features = cpmdc_feature_table();
  assert_non_null(features);
  assert_true(cpmdc_feature_count() > 0);
  for (size_t i = 0;
       i < sizeof(required_abi_features) / sizeof(required_abi_features[0]);
       ++i) {
    const CPMDCFeatureEntry *feature =
        cpmdc_feature_find(required_abi_features[i]);
    assert_non_null(feature);
    assert_string_equal(feature->feature_id, required_abi_features[i]);
    assert_int_equal(feature->kind, CPMDC_FEATURE_ABI);
    assert_int_equal(feature->stub_applicable, 1);
  }
  cpmdc_finalize();
}

static void expect_stub_entry(const char *entry) {
  const char *err = cpmdc_last_error();
  assert_non_null(err);
  assert_non_null(strstr(err, "stub"));
  assert_non_null(strstr(err, entry));
  assert_int_equal(cpmdc_last_error_code(), CPMDC_ERROR_UNAVAILABLE);
}

static void test_stub_failing_calls_set_last_error(void **state) {
  (void)state;
  assert_int_equal(cpmdc_params_method(NULL, 0, NULL), -1);
  expect_stub_entry("cpmdc_params_method");
  assert_int_equal(cpmdc_set_params(NULL, 0), -1);
  expect_stub_entry("cpmdc_set_params");
  assert_int_equal(cpmdc_configure(NULL, 0), -1);
  expect_stub_entry("cpmdc_configure");
  assert_null(cpmdc_session_create(NULL, 0));
  expect_stub_entry("cpmdc_session_create");
  assert_int_equal(cpmdc_session_set_params(NULL, NULL, 0), -1);
  expect_stub_entry("cpmdc_session_set_params");
  assert_int_equal(cpmdc_session_set_constant_cutoff(NULL, 30.0, 0.0, 0.0), -1);
  expect_stub_entry("cpmdc_session_set_constant_cutoff");
  assert_int_equal(
      cpmdc_session_set_external_charges(NULL, 0, NULL, NULL, NULL), -1);
  expect_stub_entry("cpmdc_session_set_external_charges");
  assert_int_equal(
      cpmdc_session_last_external_charge_forces(NULL, NULL, 0), -1);
  expect_stub_entry("cpmdc_session_last_external_charge_forces");
  assert_int_equal(cpmdc_session_copy_orbitals(NULL, 0, 1), -1);
  expect_stub_entry("cpmdc_session_copy_orbitals");
  assert_null(cpmdc_session_create_from_config(NULL, 0));
  expect_stub_entry("cpmdc_session_create_from_config");
  assert_int_equal(cpmdc_session_configure(NULL, NULL, 0), -1);
  expect_stub_entry("cpmdc_session_configure");
  assert_int_equal(cpmdc_bind_calculator(1), -1);
  expect_stub_entry("cpmdc_bind_calculator");
  assert_int_equal(cpmdc_adopt_calculator_comm(NULL, 0, 1), -1);
  expect_stub_entry("cpmdc_adopt_calculator_comm");
  assert_int_equal(cpmdc_adopted_comm(NULL, 0), -1);
  expect_stub_entry("cpmdc_adopt_calculator_comm");
  assert_int_equal(cpmdc_potential_result_size_for_force_input(NULL, 0), 0);
  expect_stub_entry("cpmdc_potential_result_size_for_force_input");
  assert_int_equal(cpmdc_hessian_result_size_for_force_input(NULL, 0), 0);
  expect_stub_entry("cpmdc_hessian_result_size_for_force_input");
  assert_int_equal(cpmdc_energy_result_size_for_force_input(NULL, 0), 0);
  expect_stub_entry("cpmdc_energy_result_size_for_force_input");
  assert_int_equal(cpmdc_forces_result_size_for_force_input(NULL, 0), 0);
  expect_stub_entry("cpmdc_forces_result_size_for_force_input");
  assert_int_equal(cpmdc_gradient_result_size_for_force_input(NULL, 0), 0);
  expect_stub_entry("cpmdc_gradient_result_size_for_force_input");
  assert_int_equal(cpmdc_dipole_result_size_for_force_input(NULL, 0), 0);
  expect_stub_entry("cpmdc_dipole_result_size_for_force_input");
  assert_int_equal(cpmdc_polarizability_result_size_for_force_input(NULL, 0),
                   0);
  expect_stub_entry("cpmdc_polarizability_result_size_for_force_input");
  assert_int_equal(cpmdc_stress_result_size_for_force_input(NULL, 0), 0);
  expect_stub_entry("cpmdc_stress_result_size_for_force_input");
  assert_int_equal(cpmdc_session_reset_topology(NULL), -1);
  expect_stub_entry("cpmdc_session_reset_topology");

  CPMDCResult energy = cpmdc_energy(0, NULL, NULL, NULL, 0);
  assert_int_equal(energy.ok, 0);
  expect_stub_entry("cpmdc_energy");
  assert_string_equal(cpmdc_last_error(), energy.message);
  CPMDCResult gradient = cpmdc_energy_gradient(0, NULL, NULL, NULL, 0, NULL);
  assert_int_equal(gradient.ok, 0);
  expect_stub_entry("cpmdc_energy_gradient");
  CPMDCResult forces = cpmdc_energy_forces(0, NULL, NULL, NULL, 0, NULL);
  assert_int_equal(forces.ok, 0);
  expect_stub_entry("cpmdc_energy_forces");
  assert_int_equal(cpmdc_hessian(0, NULL, NULL, NULL, NULL, 0, NULL).ok, 0);
  expect_stub_entry("cpmdc_hessian");
  assert_int_equal(cpmdc_dipole(0, NULL, NULL, NULL, NULL, 0, NULL).ok, 0);
  expect_stub_entry("cpmdc_dipole");
  assert_int_equal(cpmdc_polarizability(0, NULL, NULL, NULL, NULL, 0, NULL).ok,
                   0);
  expect_stub_entry("cpmdc_polarizability");
  assert_int_equal(cpmdc_stress(0, NULL, NULL, NULL, NULL, 0, NULL).ok, 0);
  expect_stub_entry("cpmdc_stress");
  CPMDCResult session_energy = cpmdc_session_energy(NULL, 0, NULL, NULL);
  assert_int_equal(session_energy.ok, 0);
  expect_stub_entry("cpmdc_session_energy");
  CPMDCResult session_gradient =
      cpmdc_session_energy_gradient(NULL, 0, NULL, NULL, NULL);
  assert_int_equal(session_gradient.ok, 0);
  expect_stub_entry("cpmdc_session_energy_gradient");
  CPMDCResult session_forces =
      cpmdc_session_energy_forces(NULL, 0, NULL, NULL, NULL);
  assert_int_equal(session_forces.ok, 0);
  expect_stub_entry("cpmdc_session_energy_forces");
  assert_int_equal(cpmdc_session_calculate_energy(NULL, NULL, 0).ok, 0);
  expect_stub_entry("cpmdc_session_calculate_energy");
  CPMDCResult session_step =
      cpmdc_session_calculate_forces(NULL, NULL, 0, NULL, 0);
  assert_int_equal(session_step.ok, 0);
  expect_stub_entry("cpmdc_session_calculate_forces");
  assert_int_equal(cpmdc_session_calculate_gradient(NULL, NULL, 0, NULL, 0).ok,
                   0);
  expect_stub_entry("cpmdc_session_calculate_gradient");
  CPMDCResult session_result =
      cpmdc_session_calculate_result(NULL, NULL, 0, NULL, 0, NULL);
  assert_int_equal(session_result.ok, 0);
  expect_stub_entry("cpmdc_session_calculate_result");
  assert_int_equal(
      cpmdc_session_calculate_energy_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  expect_stub_entry("cpmdc_session_calculate_energy_result");
  assert_int_equal(
      cpmdc_session_calculate_forces_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  expect_stub_entry("cpmdc_session_calculate_forces_result");
  assert_int_equal(
      cpmdc_session_calculate_gradient_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  expect_stub_entry("cpmdc_session_calculate_gradient_result");
  assert_int_equal(
      cpmdc_session_calculate_dipole_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  expect_stub_entry("cpmdc_session_calculate_dipole_result");
  assert_int_equal(
      cpmdc_session_calculate_stress_result(NULL, NULL, 0, NULL, 0, NULL).ok,
      0);
  expect_stub_entry("cpmdc_session_calculate_stress_result");
  /* A refused response leaves the caller's array alone. */
  double hessian[9], polarizability[9], dipole[3], stress_out[9], untouched[9];
  memset(hessian, 0xab, sizeof(hessian));
  memset(polarizability, 0xab, sizeof(polarizability));
  memset(dipole, 0xab, sizeof(dipole));
  memset(stress_out, 0xab, sizeof(stress_out));
  memset(untouched, 0xab, sizeof(untouched));
  CPMDCResult session_hessian =
      cpmdc_session_hessian(NULL, 1, NULL, NULL, NULL, hessian);
  assert_int_equal(session_hessian.ok, 0);
  expect_stub_entry("cpmdc_session_hessian");
  assert_string_equal(cpmdc_last_error(), session_hessian.message);
  assert_memory_equal(hessian, untouched, sizeof(hessian));
  CPMDCResult session_dipole =
      cpmdc_session_dipole(NULL, 1, NULL, NULL, NULL, dipole);
  assert_int_equal(session_dipole.ok, 0);
  expect_stub_entry("cpmdc_session_dipole");
  assert_memory_equal(dipole, untouched, sizeof(dipole));
  CPMDCResult session_polarizability =
      cpmdc_session_polarizability(NULL, 1, NULL, NULL, NULL, polarizability);
  assert_int_equal(session_polarizability.ok, 0);
  expect_stub_entry("cpmdc_session_polarizability");
  assert_memory_equal(polarizability, untouched, sizeof(polarizability));
  CPMDCResult session_stress =
      cpmdc_session_stress(NULL, 1, NULL, NULL, NULL, stress_out);
  assert_int_equal(session_stress.ok, 0);
  expect_stub_entry("cpmdc_session_stress");
  assert_memory_equal(stress_out, untouched, sizeof(stress_out));
  CPMDCResult hessian_result =
      cpmdc_session_calculate_hessian_result(NULL, NULL, 0, NULL, 0, NULL);
  assert_int_equal(hessian_result.ok, 0);
  expect_stub_entry("cpmdc_session_calculate_hessian_result");
  CPMDCResult polarizability_result =
      cpmdc_session_calculate_polarizability_result(NULL, NULL, 0, NULL, 0,
                                                    NULL);
  assert_int_equal(polarizability_result.ok, 0);
  expect_stub_entry("cpmdc_session_calculate_polarizability_result");
  double energy_au = 0.0;
  assert_int_equal(cpmdc_session_calculate_au(NULL, 0, NULL, NULL, NULL,
                                              &energy_au, NULL, NULL),
                   -1);
  expect_stub_entry("cpmdc_session_calculate_au");
  CPMDCResult one_shot = cpmdc_calculate_result(NULL, 0, NULL, 0, NULL, 0, NULL);
  assert_int_equal(one_shot.ok, 0);
  expect_stub_entry("cpmdc_calculate_result");
  CPMDCResult one_shot_config =
      cpmdc_calculate_result_from_config(NULL, 0, NULL, 0, NULL, 0, NULL);
  assert_int_equal(one_shot_config.ok, 0);
  expect_stub_entry("cpmdc_calculate_result_from_config");

  /* Snapshot readers do not replace the diagnostic from the call above. */
  expect_stub_entry("cpmdc_calculate_result_from_config");
  CPMDCStressTensor stress;
  memset(&stress, 0, sizeof(stress));
  assert_int_equal(cpmdc_last_stress(&stress), -1);
  assert_int_equal(stress.valid, 0);
  expect_stub_entry("cpmdc_calculate_result_from_config");
  CPMDCWavefunctionOptimiser opt;
  memset(&opt, 0x5a, sizeof(opt));
  assert_int_equal(cpmdc_last_wavefunction_optimiser(&opt), -1);
  assert_int_equal(opt.valid, 0);
  assert_int_equal(opt.name[0], '\0');
  assert_int_equal(cpmdc_session_last_wavefunction_optimiser(NULL, &opt), -1);
  assert_int_equal(opt.valid, 0);
  expect_stub_entry("cpmdc_calculate_result_from_config");
}

static void assert_zeroed(const void *memory, size_t n) {
  const unsigned char *bytes = memory;
  for (size_t i = 0; i < n; i++)
    assert_int_equal(bytes[i], 0);
}

static void test_stub_snapshots_zero_a_buffer(void **state) {
  (void)state;
  CPMDCSession *dummy = (CPMDCSession *)(uintptr_t)1;
  assert_int_equal(cpmdc_set_params(NULL, 0), -1);
  expect_stub_entry("cpmdc_set_params");

#define CHECK_LAST(fn, type)                                                   \
  do {                                                                         \
    type value;                                                                \
    memset(&value, 0xab, sizeof(value));                                      \
    assert_int_equal(fn(NULL), -1);                                            \
    assert_int_equal(fn(&value), -1);                                          \
    assert_zeroed(&value, sizeof(value));                                     \
  } while (0)
#define CHECK_SESSION(fn, type)                                                \
  do {                                                                         \
    type value;                                                                \
    memset(&value, 0xab, sizeof(value));                                      \
    assert_int_equal(fn(NULL, NULL), -1);                                      \
    assert_int_equal(fn(dummy, NULL), -1);                                     \
    assert_int_equal(fn(NULL, &value), -1);                                    \
    assert_zeroed(&value, sizeof(value));                                     \
    memset(&value, 0xab, sizeof(value));                                      \
    assert_int_equal(fn(dummy, &value), -1);                                   \
    assert_zeroed(&value, sizeof(value));                                     \
  } while (0)

  CHECK_LAST(cpmdc_last_charge_integrals, CPMDCChargeIntegrals);
  CHECK_LAST(cpmdc_last_multi_state_energies, CPMDCMultiStateEnergies);
  CHECK_LAST(cpmdc_last_md_trajectory_row, CPMDCMDTrajectoryRow);
  CHECK_LAST(cpmdc_last_property_snapshot, CPMDCPropertySnapshot);
  CHECK_LAST(cpmdc_last_stress, CPMDCStressTensor);
  CHECK_LAST(cpmdc_last_rank_spread, CPMDCRankSpread);
  CHECK_LAST(cpmdc_last_energy_components, CPMDCEnergyComponents);
  CHECK_SESSION(cpmdc_session_last_energy_components, CPMDCEnergyComponents);
  CHECK_SESSION(cpmdc_session_last_charge_integrals, CPMDCChargeIntegrals);
  CHECK_SESSION(cpmdc_session_last_multi_state_energies, CPMDCMultiStateEnergies);
  CHECK_SESSION(cpmdc_session_last_md_trajectory_row, CPMDCMDTrajectoryRow);
  CHECK_SESSION(cpmdc_session_last_property_snapshot, CPMDCPropertySnapshot);
  CHECK_SESSION(cpmdc_session_last_stress, CPMDCStressTensor);
#undef CHECK_LAST
#undef CHECK_SESSION
  expect_stub_entry("cpmdc_set_params");
}

int main(void) {
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_stub_reports_unavailable),
      cmocka_unit_test(test_stub_failing_calls_set_last_error),
      cmocka_unit_test(test_stub_snapshots_zero_a_buffer),
  };
  return cmocka_run_group_tests(tests, NULL, NULL);
}
