Add per-operation C ABI parity entry points matching `nwchemc`
(`cpmdc_hessian`, `cpmdc_dipole`, `cpmdc_polarizability`, `cpmdc_stress`,
`cpmdc_session_reset_topology`, `cpmdc_session_dipole`, `cpmdc_session_stress`,
`cpmdc_session_calculate_energy`, `cpmdc_session_calculate_gradient`,
`cpmdc_session_calculate_{energy,forces,gradient,dipole,stress}_result`, and
`cpmdc_{energy,forces,gradient,dipole,polarizability,stress}_result_size_for_force_input`),
advertise `Capabilities.Operation.dipole`, and document the process-global
Fortran `SAVE` serialization contract.
