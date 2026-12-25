#include "cpmdc_spin_state.h"

#include <math.h>
#include <stdio.h>

int cpmdc_format_impossible_spin(char *buf, size_t cap, double electrons,
                                 double charge, int multiplicity) {
  const double slack = 1.0e-4;
  double whole = floor(electrons + 0.5);
  int is_whole = fabs(electrons - whole) <= slack;
  double unpaired = (double)multiplicity - 1.0;
  if (!buf || cap == 0)
    return 0;
  if (electrons < -slack) {
    snprintf(buf, cap,
             "charge %.10g removes more electrons than the pseudopotentials "
             "have: %.10g would be left",
             charge, electrons);
    return 1;
  }
  if (multiplicity == 0)
    return 0;
  if (multiplicity < 0) {
    snprintf(buf, cap, "multiplicity %d is not possible: 2S + 1 is at least 1",
             multiplicity);
    return 1;
  }
  if (unpaired > electrons + slack) {
    snprintf(buf, cap,
             "the electron count does not allow multiplicity %d: it needs %.0f "
             "unpaired electron%s, and the pseudopotentials and charge %.10g "
             "leave %.10g",
             multiplicity, unpaired, unpaired == 1.0 ? "" : "s", charge,
             electrons);
    return 1;
  }
  if (is_whole && fmod(whole - unpaired, 2.0) != 0.0) {
    int odd = fmod(whole, 2.0) != 0.0;
    snprintf(buf, cap,
             "the electron count does not allow multiplicity %d: the "
             "pseudopotentials and charge %.10g leave %.0f electron%s, and an "
             "%s count needs an %s multiplicity",
             multiplicity, charge, whole, whole == 1.0 ? "" : "s",
             odd ? "odd" : "even", odd ? "even" : "odd");
    return 1;
  }
  return 0;
}
