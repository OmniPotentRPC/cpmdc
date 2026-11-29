`cpmdc_fire_integrate` used to return -1 when a force norm overflowed.
Those inputs now return 0 and take the FIRE step when the result is finite.
`max_step` clips that step only when it is longer than `max_step`.
The same applies when the velocity norm overflows, the force norm is finite, and
the result is finite.
