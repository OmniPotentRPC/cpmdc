/* The check of the spin multiplicity against the electron count. The Fortran
 * embed reads the count from the pseudopotentials and the charge; this file
 * decides and words the refusal. */
#pragma once

#include <stddef.h>

/* Write to buf why `electrons` electrons, left by the pseudopotentials and
 * `charge`, cannot have the spin multiplicity 2S + 1 = `multiplicity`.
 * multiplicity 0 names no spin state, and only a negative count is refused.
 * A count that is not an integer has no parity to check. Returns 1 when the
 * state is impossible and 0, with buf untouched, when it is possible. */
int cpmdc_format_impossible_spin(char *buf, size_t cap, double electrons,
                                 double charge, int multiplicity);

/* The same check. An impossible state is recorded as the embed failure of
 * this call with CPMDC_ERROR_INVALID_ARGUMENT. */
int cpmdc_note_impossible_spin(double electrons, double charge,
                               int multiplicity);
