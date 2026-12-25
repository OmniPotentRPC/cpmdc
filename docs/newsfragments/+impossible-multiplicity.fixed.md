A spin multiplicity that the electron count does not allow is refused before the
SCF, with `CPMDC_ERROR_INVALID_ARGUMENT` and a message that names the count and
the charge.
The count is what the pseudopotentials and the charge leave.
Before, an odd count with multiplicity 1 returned the energy of half-filled
orbitals, and more unpaired electrons than electrons corrupted memory.
A message that leaves the multiplicity unset reads as multiplicity 1, so an odd
count now needs multiplicity 2 or more, or `lsd`.
