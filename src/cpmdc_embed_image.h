/* Caller-owned embed result. One calculator holds one of these.
 * Module variables do not. */
#pragma once

#include "cpmdc.h"

/* Hirshfeld charges sit beside the public snapshot. Callers of
 * cpmdc_last_property_snapshot() still receive the historical
 * CPMDCPropertySnapshot and nothing past it. */
#define CPMDC_EMBED_CHARGE_CAP 1365

typedef struct CPMDCEmbedCharges {
  int valid;
  size_t count;
  double values[CPMDC_EMBED_CHARGE_CAP];
} CPMDCEmbedCharges;

typedef struct CPMDCEmbedImage {
  CPMDCEnergyComponents energy;
  CPMDCChargeIntegrals charge;
  CPMDCMultiStateEnergies multi;
  CPMDCMDTrajectoryRow md;
  CPMDCPropertySnapshot prop;
  CPMDCEmbedCharges charges;
  CPMDCStressTensor stress;
  double warm_cell[9];
  int warm_cell_set;
  int warm_has_cell;
  int cfg_warm_steps;
  int cfg_set;
  char functional[64];
  double cutoff_ry;
  int cfg_charge;
  int multiplicity;
  /* Owned method deck. NULL when unset. input_deck_len is the byte count
   * and does not include the trailing NUL; the allocation is one past it. */
  char *input_deck;
  int input_deck_len;
  char cpmd_root[1024];
  /* permanentDir, else scratchDir. Empty: host working directory. */
  char output_dir[1024];
  /* Optimiser that produced the last SCF. 32-byte name includes the NUL. */
  CPMDCWavefunctionOptimiser wf_optimiser;
  /* Linear-response requests. cfg_polarizability is the one in the
   * parameters and holds for every evaluation. The entry points set the
   * other two for one evaluation and clear them after it.
   * hessian_h_bohr2, when it is not NULL, receives (3 n_atoms)^2 doubles,
   * row-major, in the caller's atom order. */
  int cfg_polarizability;
  int want_polarizability;
  double *hessian_h_bohr2;
} CPMDCEmbedImage;
