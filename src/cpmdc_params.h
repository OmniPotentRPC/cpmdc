#pragma once

#include "Potentials.capnp.h"

#include <stddef.h>

#define CPMDC_BLOCKS 16384
#define CPMDC_BOHR_TO_ANGSTROM 0.529177210903

int cpmdc_params_root(const void *params_capnp, size_t params_capnp_size_bytes,
                      struct capn *arena, CPMDParams_ptr *params);

void cpmdc_params_release(struct capn *arena);

const char *cpmdc_params_text_or(capn_text text, const char *fallback);

/** Scalar overrides merged over params-derived values (common overlay). */
typedef struct CPMDCScalarOverrides {
  const char *functional; /* NULL or empty => keep params value. */
  double cutoff_ry;       /* <= 0 => keep. */
  int has_charge;
  int charge;
  int has_multiplicity;
  int multiplicity;
  /* Fermi smearing from common overlay: FREE-ENERGY + TEMPERATURE ELECTRON. */
  int free_energy;
  double temperature_electron; /* Kelvin; <= 0 => omit. */
  /* Dispersion scaling s6 from common overlay into vdwParams. */
  double vdw_s6; /* <= 0 => keep params value. */
  /* CONSTANT CUTOFF E0, A, and sigma in Ry. constant_cutoff_ry <= 0 => none;
   * a height or width <= 0 => 50 times the basis cutoff, or E0 / 10. */
  double constant_cutoff_ry;
  double constant_cutoff_height_ry;
  double constant_cutoff_width_ry;
} CPMDCScalarOverrides;

/** Why the last render on this thread rejected the message; "" if unknown. */
const char *cpmdc_params_render_reason(void);

/** Which scalars a message sets itself, in the top-level fields or a typed
 *  &SYSTEM or &DFT section. A field set to its schema default (functional
 *  BLYP, cutoff 70 Ry, charge 0 with hasCharge false, multiplicity 1) reads
 *  as unset. Zero charge with hasCharge true is explicit. */
typedef struct CPMDCTypedScalars {
  int functional;
  int cutoff;
  int charge;
  int multiplicity;
} CPMDCTypedScalars;

int cpmdc_params_typed_scalars(CPMDParams_ptr params,
                               CPMDCTypedScalars *typed);

int cpmdc_params_has_explicit_charge(CPMDParams_ptr params);

/**
 * The functional, cutoff, charge, and multiplicity of a message. Both deck
 * renderers and the configuration the embed records read these values. A
 * value a typed field sets beats `overrides`, `overrides` beats a schema
 * default, and a typed section beats the top-level field. The override
 * cutoff is in Ry.
 */
int cpmdc_params_effective_config(CPMDParams_ptr params, char *functional,
                                  size_t functional_size, double *cutoff_ry,
                                  int *charge, int *multiplicity);

int cpmdc_params_effective_config_ov(CPMDParams_ptr params,
                                     const CPMDCScalarOverrides *overrides,
                                     char *functional, size_t functional_size,
                                     double *cutoff_ry, int *charge,
                                     int *multiplicity);

/** Render the deck with scalar overrides applied to derived values. */
int cpmdc_params_render_input_deck_ov(CPMDParams_ptr params,
                                      const CPMDCScalarOverrides *overrides,
                                      char *dst, size_t dst_size);

/** Render into a new allocation sized to the text. Caller frees *deck. */
int cpmdc_params_render_input_deck_alloc(CPMDParams_ptr params,
                                         const CPMDCScalarOverrides *overrides,
                                         char **deck);

int cpmdc_params_render_deck_with_geometry_ov(
    CPMDParams_ptr params, const CPMDCScalarOverrides *overrides, int n_atoms,
    const double *positions_ang, const int *atomic_numbers,
    const double *cell_ang, int has_cell, char *dst, size_t dst_size);

/** Render a full CPMD input deck (&SECTION ... &END) into dst. */
int cpmdc_params_render_input_deck(CPMDParams_ptr params, char *dst,
                                   size_t dst_size);

/**
 * Render deck with &ATOMS coordinates from Cap'n Proto geometry (Angstrom).
 * PP paths come from CPMDParams atoms.pseudopotentials; groups by Z via element
 * symbol (H=1, O=8, …) matching ForceInput atomic_numbers.
 */
int cpmdc_params_render_deck_with_geometry(
    CPMDParams_ptr params, int n_atoms, const double *positions_ang,
    const int *atomic_numbers, const double *cell_ang, int has_cell, char *dst,
    size_t dst_size);

int cpmdc_force_input_root(const void *force_input_capnp,
                           size_t force_input_capnp_size_bytes,
                           struct capn *arena, ForceInput_ptr *force_input);

int cpmdc_force_input_atom_count(ForceInput_ptr force_input, size_t *n_atoms,
                                 int *has_cell);

int cpmdc_force_input_copy_geometry(ForceInput_ptr force_input,
                                    double *positions_ang, int *atomic_numbers,
                                    size_t atom_capacity, double *cell_ang,
                                    int *has_cell);

int cpmdc_force_input_result_factors(ForceInput_ptr force_input,
                                     double *energy_factor,
                                     double *force_factor);

/** Convert Ha/Bohr^3 stress to ForceInput energyUnit / lengthUnit^3. */
int cpmdc_force_input_stress_result_factors(ForceInput_ptr force_input,
                                            double *energy_factor,
                                            double *stress_factor);

size_t cpmdc_potential_result_flat_size(size_t force_count);

/** The same with a force_count by force_count Hessian; 0 on overflow. */
size_t cpmdc_hessian_result_flat_size(size_t force_count);

struct CPMDCEmbedImage;

/**
 * @param stress_factor Multiplier applied to native Ha/Bohr^3 stress from the
 *        embed snapshot (1.0 leaves atomic units).
 * @param image Caller-owned snapshot. NULL leaves component lists invalid.
 */
int cpmdc_potential_result_write(double energy, const double *forces,
                                 size_t force_count, double stress_factor,
                                 const struct CPMDCEmbedImage *image,
                                 void *potential_result_capnp,
                                 size_t potential_result_capacity_bytes,
                                 size_t *potential_result_size_bytes);

/**
 * The same message with the Hessian. `hessian` holds force_count^2 doubles,
 * row-major, and each is multiplied by `hessian_factor`. NULL leaves the
 * list out, as cpmdc_potential_result_write() does.
 */
int cpmdc_hessian_result_write(double energy, const double *forces,
                               size_t force_count, double stress_factor,
                               const double *hessian, double hessian_factor,
                               const struct CPMDCEmbedImage *image,
                               void *potential_result_capnp,
                               size_t potential_result_capacity_bytes,
                               size_t *potential_result_size_bytes);
int cpmdc_params_reject_unsupported_inputs(const char *functional, const char *input_deck);

/**
 * Why a rendered deck cannot run, or NULL. Only the sections that name the
 * setting are read: DIPOLE DYNAMICS in &CPMD together with KPOINTS in
 * &SYSTEM, which OpenCPMD stops on in localize2. An exclamation mark starts
 * a comment that runs to the end of the line, so a commented keyword is not
 * a setting. The text is static.
 */
const char *cpmdc_params_deck_conflict(const char *input_deck);

/** Non-zero when a CPMDPropSection of the message sets `polarizability`. */
int cpmdc_params_wants_polarizability(const void *params_capnp,
                                      size_t params_capnp_size_bytes);

/* permanentDir when set, otherwise scratchDir. Empty string when neither is. */
int cpmdc_params_copy_output_dir(const void *params_capnp,
                                 size_t params_capnp_size_bytes, char *dst,
                                 size_t dst_cap);

/* 1 and *order set when the last &CPMD section is valid XLBOMD.
 * 0 and *order = -1 when that section is not XLBOMD.
 * -1 when any &CPMD section names XLBOMD with an order that is not
 * 0 or 3 through 9. */
int cpmdc_params_xlbomd_order(CPMDParams_ptr params, int *order);
