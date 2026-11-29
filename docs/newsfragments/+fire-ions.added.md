`libcpmdc_fire` relaxes ions with FIRE as `control` plus `integrate` around a
new force when a coordinate moves backward.
`control` applies the power test, the time step, and the mixing weight.
`integrate` applies the semi-implicit Euler update and the displacement limit.
The session does not call it, and existing calculations stay on their present
path.
