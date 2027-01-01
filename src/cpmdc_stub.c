#include "cpmdc.h"
#include "cpmdc_adopt.h"
#include "cpmdc_xlbomd.h"

#include <stdio.h>

#ifndef CPMDC_VERSION_STRING
#define CPMDC_VERSION_STRING "unknown"
#endif

static _Thread_local char g_last_error[512];

const char *cpmdc_last_error(void) { return g_last_error; }
CPMDCErrorCode cpmdc_last_error_code(void) {
  return g_last_error[0] ? CPMDC_ERROR_UNAVAILABLE : CPMDC_ERROR_NONE;
}

static void stub_store_error(const char *entry) {
  if (entry && entry[0] != '\0')
    snprintf(g_last_error, sizeof(g_last_error),
             "OpenCPMD embed not available in cpmdc stub (%s)", entry);
  else
    snprintf(g_last_error, sizeof(g_last_error),
             "OpenCPMD embed not available in cpmdc stub");
}
#include <string.h>

static CPMDCResult stub_fail(const char *entry) {
  CPMDCResult r;
  r.ok = 0;
  r.energy_h = 0.0;
  stub_store_error(entry);
  snprintf(r.message, sizeof(r.message), "%s", cpmdc_last_error());
  return r;
}

int cpmdc_set_params(const void *params_capnp, size_t params_capnp_size_bytes) {
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  stub_store_error("cpmdc_set_params");
  return -1;
}

int cpmdc_params_method(const void *params_capnp,
                        size_t params_capnp_size_bytes,
                        CPMDCMethodInfo *out) {
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  if (out)
    memset(out, 0, sizeof(*out));
  stub_store_error("cpmdc_params_method");
  return -1;
}

int cpmdc_configure(const void *config_capnp,
                    size_t config_capnp_size_bytes) {
  (void)config_capnp;
  (void)config_capnp_size_bytes;
  stub_store_error("cpmdc_configure");
  return -1;
}

CPMDCSession *cpmdc_session_create_from_config(
    const void *config_capnp, size_t config_capnp_size_bytes) {
  (void)config_capnp;
  (void)config_capnp_size_bytes;
  stub_store_error("cpmdc_session_create_from_config");
  return NULL;
}

int cpmdc_session_configure(CPMDCSession *session, const void *config_capnp,
                            size_t config_capnp_size_bytes) {
  (void)session;
  (void)config_capnp;
  (void)config_capnp_size_bytes;
  stub_store_error("cpmdc_session_configure");
  return -1;
}

CPMDCResult cpmdc_energy_gradient(int n_atoms, const double *positions_ang,
                                  const int *atomic_numbers,
                                  const void *params_capnp,
                                  size_t params_capnp_size_bytes,
                                  double *grad_h_bohr) {
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)grad_h_bohr;
  return stub_fail("cpmdc_energy_gradient");
}

CPMDCResult cpmdc_energy(int n_atoms, const double *positions_ang,
                         const int *atomic_numbers, const void *params_capnp,
                         size_t params_capnp_size_bytes) {
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  return stub_fail("cpmdc_energy");
}

CPMDCResult cpmdc_energy_forces(int n_atoms, const double *positions_ang,
                                const int *atomic_numbers,
                                const void *params_capnp,
                                size_t params_capnp_size_bytes,
                                double *forces_h_bohr) {
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)forces_h_bohr;
  return stub_fail("cpmdc_energy_forces");
}

CPMDCResult cpmdc_hessian(int n_atoms, const double *positions_ang,
                          const int *atomic_numbers, const double *cell_ang,
                          const void *params_capnp,
                          size_t params_capnp_size_bytes,
                          double *hessian_h_bohr2) {
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)cell_ang;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)hessian_h_bohr2;
  return stub_fail("cpmdc_hessian");
}

CPMDCResult cpmdc_dipole(int n_atoms, const double *positions_ang,
                         const int *atomic_numbers, const double *cell_ang,
                         const void *params_capnp,
                         size_t params_capnp_size_bytes, double *dipole_au) {
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)cell_ang;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)dipole_au;
  return stub_fail("cpmdc_dipole");
}

CPMDCResult cpmdc_polarizability(int n_atoms, const double *positions_ang,
                                 const int *atomic_numbers,
                                 const double *cell_ang,
                                 const void *params_capnp,
                                 size_t params_capnp_size_bytes,
                                 double *polarizability_bohr3) {
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)cell_ang;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)polarizability_bohr3;
  return stub_fail("cpmdc_polarizability");
}

CPMDCResult cpmdc_stress(int n_atoms, const double *positions_ang,
                         const int *atomic_numbers, const double *cell_ang,
                         const void *params_capnp,
                         size_t params_capnp_size_bytes,
                         double *stress_h_bohr3) {
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)cell_ang;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)stress_h_bohr3;
  return stub_fail("cpmdc_stress");
}

const char *cpmdc_version(void) { return "cpmdc-stub/" CPMDC_VERSION_STRING; }

int cpmdc_abi_version(void) { return CPMDC_ABI_VERSION; }

int cpmdc_available(void) { return 0; }

void cpmdc_finalize(void) {}

CPMDCSession *cpmdc_session_create(const void *params_capnp,
                                   size_t params_capnp_size_bytes) {
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  stub_store_error("cpmdc_session_create");
  return NULL;
}

int cpmdc_session_set_params(CPMDCSession *session, const void *params_capnp,
                             size_t params_capnp_size_bytes) {
  (void)session;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  stub_store_error("cpmdc_session_set_params");
  return -1;
}

int cpmdc_session_set_constant_cutoff(CPMDCSession *session, double cutoff_ry,
                                      double height_ry, double width_ry) {
  (void)session;
  (void)cutoff_ry;
  (void)height_ry;
  (void)width_ry;
  stub_store_error("cpmdc_session_set_constant_cutoff");
  return -1;
}

int cpmdc_session_set_external_charges(
    CPMDCSession *session, size_t n_charges, const double *positions_ang,
    const double *charges_e, const double *widths_ang) {
  (void)session;
  (void)n_charges;
  (void)positions_ang;
  (void)charges_e;
  (void)widths_ang;
  stub_store_error("cpmdc_session_set_external_charges");
  return -1;
}

int cpmdc_session_last_external_charge_forces(
    const CPMDCSession *session, double *forces_h_bohr, size_t forces_len) {
  (void)session;
  (void)forces_h_bohr;
  (void)forces_len;
  stub_store_error("cpmdc_session_last_external_charge_forces");
  return -1;
}

int cpmdc_session_reset_topology(CPMDCSession *session) {
  (void)session;
  stub_store_error("cpmdc_session_reset_topology");
  return -1;
}

void cpmdc_session_destroy(CPMDCSession *session) { (void)session; }

int cpmdc_session_clear_result_cache(CPMDCSession *session) {
  (void)session;
  stub_store_error("cpmdc_session_clear_result_cache");
  return -1;
}

int cpmdc_session_last_result_reused(const CPMDCSession *session) {
  (void)session;
  return -1;
}

int cpmdc_session_select_orbitals(CPMDCSession *session, long long key) {
  (void)session;
  (void)key;
  stub_store_error("cpmdc_session_select_orbitals");
  return -1;
}

int cpmdc_session_copy_orbitals(CPMDCSession *session, long long from_key,
                                long long to_key) {
  (void)session;
  (void)from_key;
  (void)to_key;
  stub_store_error("cpmdc_session_copy_orbitals");
  return -1;
}

CPMDCResult cpmdc_session_energy(CPMDCSession *session, int n_atoms,
                                 const double *positions_ang,
                                 const int *atomic_numbers) {
  (void)session;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  return stub_fail("cpmdc_session_energy");
}

CPMDCResult cpmdc_session_energy_gradient(CPMDCSession *session, int n_atoms,
                                          const double *positions_ang,
                                          const int *atomic_numbers,
                                          double *grad_h_bohr) {
  (void)session;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)grad_h_bohr;
  return stub_fail("cpmdc_session_energy_gradient");
}

CPMDCResult cpmdc_session_energy_forces(CPMDCSession *session, int n_atoms,
                                        const double *positions_ang,
                                        const int *atomic_numbers,
                                        double *forces_h_bohr) {
  (void)session;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)forces_h_bohr;
  return stub_fail("cpmdc_session_energy_forces");
}

CPMDCResult cpmdc_session_hessian(CPMDCSession *session, int n_atoms,
                                  const double *positions_ang,
                                  const int *atomic_numbers,
                                  const double *cell_ang,
                                  double *hessian_h_bohr2) {
  (void)session;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)cell_ang;
  (void)hessian_h_bohr2;
  return stub_fail("cpmdc_session_hessian");
}

CPMDCResult cpmdc_session_polarizability(CPMDCSession *session, int n_atoms,
                                         const double *positions_ang,
                                         const int *atomic_numbers,
                                         const double *cell_ang,
                                         double *polarizability_bohr3) {
  (void)session;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)cell_ang;
  (void)polarizability_bohr3;
  return stub_fail("cpmdc_session_polarizability");
}

CPMDCResult cpmdc_session_dipole(CPMDCSession *session, int n_atoms,
                                 const double *positions_ang,
                                 const int *atomic_numbers,
                                 const double *cell_ang, double *dipole_au) {
  (void)session;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)cell_ang;
  (void)dipole_au;
  return stub_fail("cpmdc_session_dipole");
}

CPMDCResult cpmdc_session_stress(CPMDCSession *session, int n_atoms,
                                 const double *positions_ang,
                                 const int *atomic_numbers,
                                 const double *cell_ang,
                                 double *stress_h_bohr3) {
  (void)session;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)cell_ang;
  (void)stress_h_bohr3;
  return stub_fail("cpmdc_session_stress");
}

CPMDCResult cpmdc_session_calculate_energy(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  return stub_fail("cpmdc_session_calculate_energy");
}

CPMDCResult cpmdc_session_calculate_forces(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, double *forces_h_bohr,
    size_t forces_len) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)forces_h_bohr;
  (void)forces_len;
  return stub_fail("cpmdc_session_calculate_forces");
}

CPMDCResult cpmdc_session_calculate_gradient(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, double *gradient_h_bohr,
    size_t gradient_len) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)gradient_h_bohr;
  (void)gradient_len;
  return stub_fail("cpmdc_session_calculate_gradient");
}

CPMDCResult cpmdc_session_calculate_result(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_session_calculate_result");
}

CPMDCResult cpmdc_session_calculate_energy_result(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_session_calculate_energy_result");
}

CPMDCResult cpmdc_session_calculate_forces_result(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_session_calculate_forces_result");
}

CPMDCResult cpmdc_session_calculate_gradient_result(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_session_calculate_gradient_result");
}

CPMDCResult cpmdc_session_calculate_dipole_result(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_session_calculate_dipole_result");
}

CPMDCResult cpmdc_session_calculate_stress_result(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_session_calculate_stress_result");
}

CPMDCResult cpmdc_session_calculate_hessian_result(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_session_calculate_hessian_result");
}

CPMDCResult cpmdc_session_calculate_polarizability_result(
    CPMDCSession *session, const void *force_input_capnp,
    size_t force_input_capnp_size_bytes, void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes) {
  (void)session;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_session_calculate_polarizability_result");
}

int cpmdc_session_calculate_au(CPMDCSession *session, int n_atoms,
                               const double *positions_bohr,
                               const int *atomic_numbers,
                               const double *cell_bohr, double *energy_h,
                               double *forces_h_bohr, double *virial_h) {
  (void)session;
  (void)n_atoms;
  (void)positions_bohr;
  (void)atomic_numbers;
  (void)cell_bohr;
  (void)energy_h;
  (void)forces_h_bohr;
  (void)virial_h;
  stub_store_error("cpmdc_session_calculate_au");
  return -1;
}

CPMDCResult cpmdc_calculate_result(const void *params_capnp,
                                   size_t params_capnp_size_bytes,
                                   const void *force_input_capnp,
                                   size_t force_input_capnp_size_bytes,
                                   void *potential_result_capnp,
                                   size_t potential_result_capnp_capacity_bytes,
                                   size_t *potential_result_capnp_size_bytes) {
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_calculate_result");
}

CPMDCResult cpmdc_calculate_result_from_config(
    const void *config_capnp, size_t config_capnp_size_bytes,
    const void *force_input_capnp, size_t force_input_capnp_size_bytes,
    void *potential_result_capnp,
    size_t potential_result_capnp_capacity_bytes,
    size_t *potential_result_capnp_size_bytes) {
  (void)config_capnp;
  (void)config_capnp_size_bytes;
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  (void)potential_result_capnp;
  (void)potential_result_capnp_capacity_bytes;
  (void)potential_result_capnp_size_bytes;
  return stub_fail("cpmdc_calculate_result_from_config");
}

size_t cpmdc_potential_result_size_for_force_input(
    const void *force_input_capnp, size_t force_input_capnp_size_bytes) {
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  stub_store_error("cpmdc_potential_result_size_for_force_input");
  return 0;
}

size_t cpmdc_hessian_result_size_for_force_input(
    const void *force_input_capnp, size_t force_input_capnp_size_bytes) {
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  stub_store_error("cpmdc_hessian_result_size_for_force_input");
  return 0;
}

size_t cpmdc_energy_result_size_for_force_input(
    const void *force_input_capnp, size_t force_input_capnp_size_bytes) {
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  stub_store_error("cpmdc_energy_result_size_for_force_input");
  return 0;
}

size_t cpmdc_forces_result_size_for_force_input(
    const void *force_input_capnp, size_t force_input_capnp_size_bytes) {
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  stub_store_error("cpmdc_forces_result_size_for_force_input");
  return 0;
}

size_t cpmdc_gradient_result_size_for_force_input(
    const void *force_input_capnp, size_t force_input_capnp_size_bytes) {
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  stub_store_error("cpmdc_gradient_result_size_for_force_input");
  return 0;
}

size_t cpmdc_dipole_result_size_for_force_input(
    const void *force_input_capnp, size_t force_input_capnp_size_bytes) {
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  stub_store_error("cpmdc_dipole_result_size_for_force_input");
  return 0;
}

size_t cpmdc_polarizability_result_size_for_force_input(
    const void *force_input_capnp, size_t force_input_capnp_size_bytes) {
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  stub_store_error("cpmdc_polarizability_result_size_for_force_input");
  return 0;
}

size_t cpmdc_stress_result_size_for_force_input(
    const void *force_input_capnp, size_t force_input_capnp_size_bytes) {
  (void)force_input_capnp;
  (void)force_input_capnp_size_bytes;
  stub_store_error("cpmdc_stress_result_size_for_force_input");
  return 0;
}


int cpmdc_bind_calculator(int ranks_per_calc) {
  (void)ranks_per_calc;
  stub_store_error("cpmdc_bind_calculator");
  return -1;
}

int cpmdc_adopt_calculator_comm(const void *comm, size_t comm_bytes,
                                int ranks_per_calc) {
  char err[512];
  int index = -1;
  err[0] = '\0';
  if (cpmdc_adopt_resolve(comm, comm_bytes, ranks_per_calc, 0, &index, err,
                          sizeof(err)) != 0) {
    if (strstr(err, "does not equal") != NULL ||
        strstr(err, "aligned block") != NULL)
      snprintf(g_last_error, sizeof(g_last_error), "%s", err);
    else
      stub_store_error("cpmdc_adopt_calculator_comm");
    return -1;
  }
  if (cpmdc_adopt_commit(comm, comm_bytes) != 0) {
    stub_store_error("cpmdc_adopt_calculator_comm");
    return -1;
  }
  g_last_error[0] = '\0';
  return index;
}

int cpmdc_adopted_comm(void *out, size_t nbytes) {
  return cpmdc_adopt_copy(out, nbytes);
}

int cpmdc_last_charge_integrals(CPMDCChargeIntegrals *out) {
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}
int cpmdc_last_multi_state_energies(CPMDCMultiStateEnergies *out) {
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}
int cpmdc_last_md_trajectory_row(CPMDCMDTrajectoryRow *out) {
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}
int cpmdc_last_property_snapshot(CPMDCPropertySnapshot *out) {
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_last_stress(CPMDCStressTensor *out) {
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_last_rank_spread(CPMDCRankSpread *out) {
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_last_energy_components(CPMDCEnergyComponents *out) {
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_session_last_energy_components(const CPMDCSession *session, CPMDCEnergyComponents *out) {
  (void)session;
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_session_last_charge_integrals(const CPMDCSession *session, CPMDCChargeIntegrals *out) {
  (void)session;
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_session_last_multi_state_energies(const CPMDCSession *session, CPMDCMultiStateEnergies *out) {
  (void)session;
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_session_last_md_trajectory_row(const CPMDCSession *session, CPMDCMDTrajectoryRow *out) {
  (void)session;
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_session_last_property_snapshot(const CPMDCSession *session, CPMDCPropertySnapshot *out) {
  (void)session;
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_last_gradient(double *out, size_t capacity, size_t *count) {
  (void)out;
  (void)capacity;
  if (count)
    *count = 0;
  return -1;
}

int cpmdc_session_last_gradient(const CPMDCSession *session, double *out,
                                size_t capacity, size_t *count) {
  (void)session;
  return cpmdc_last_gradient(out, capacity, count);
}

int cpmdc_last_dipole(CPMDCDipole *out) {
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_session_last_dipole(const CPMDCSession *session, CPMDCDipole *out) {
  (void)session;
  return cpmdc_last_dipole(out);
}

int cpmdc_last_charges(double *charges, size_t length) {
  (void)charges;
  (void)length;
  return -1;
}

int cpmdc_session_last_charges(const CPMDCSession *session, double *charges,
                               size_t length) {
  (void)session;
  return cpmdc_last_charges(charges, length);
}

int cpmdc_session_last_stress(const CPMDCSession *session, CPMDCStressTensor *out) {
  (void)session;
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_last_wavefunction_optimiser(CPMDCWavefunctionOptimiser *out) {
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_session_last_wavefunction_optimiser(const CPMDCSession *session,
                                              CPMDCWavefunctionOptimiser *out) {
  (void)session;
  if (out)
    memset(out, 0, sizeof(*out));
  return -1;
}

int cpmdc_xlbomd_classify(const char *text, int len, int order,
                          int *order_out) {
  return xlbomd_classify(text, len, order, order_out);
}

int cpmdc_xlbomd_coefficients(int order, double *kappa, double *alpha,
                              double *c, int c_len) {
  return xlbomd_coefficients(order, kappa, alpha, c, c_len);
}

int cpmdc_xlbomd_propagate(int order, const double *density, int n,
                           const double *history, int nhist, double *p_next) {
  return xlbomd_propagate(order, density, n, history, nhist, p_next);
}

int cpmdc_xlbomd_observe(CPMDCSession *session, int order, long long key,
                         int has_key, const double *density, int n,
                         double *p_next) {
  (void)session;
  (void)order;
  (void)key;
  (void)has_key;
  (void)density;
  (void)n;
  (void)p_next;
  return -1;
}

void cpmdc_xlbomd_clear_key(CPMDCSession *session, long long key, int has_key) {
  (void)session;
  (void)key;
  (void)has_key;
}

int cpmdc_xlbomd_configured_order(void) { return xlbomd_configured(); }

int cpmdc_session_xlbomd_last(const CPMDCSession *session, int *order,
                              int *scf_steps, int *propagated) {
  (void)session;
  (void)order;
  (void)scf_steps;
  (void)propagated;
  stub_store_error("cpmdc_session_xlbomd_last");
  return -1;
}

int cpmdc_session_xlbomd_export(const CPMDCSession *session, void **bytes,
                                size_t *nbytes) {
  (void)session;
  if (bytes)
    *bytes = NULL;
  if (nbytes)
    *nbytes = 0;
  stub_store_error("cpmdc_session_xlbomd_export");
  return -1;
}

int cpmdc_session_xlbomd_import(CPMDCSession *session, const void *bytes,
                                size_t nbytes) {
  (void)session;
  (void)bytes;
  (void)nbytes;
  stub_store_error("cpmdc_session_xlbomd_import");
  return -1;
}
