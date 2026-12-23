`cpmdc_session_hessian` returns the second derivatives of the energy in
Hartree/Bohr^2, and `cpmdc_session_polarizability` the static polarizability in
Bohr^3.
With OpenCPMD both come from density functional perturbation theory on the
converged orbitals, so one call costs one SCF and one linear response per
nuclear coordinate or field direction.
`cpmdc_session_calculate_hessian_result` and
`cpmdc_session_calculate_polarizability_result` write the same values into a
`PotentialResult`, and `cpmdc_capabilities_result` lists both operations.
A setup whose response OpenCPMD does not have, such as k points or exact
exchange, fails before the SCF with `CPMDC_ERROR_UNSUPPORTED_RESPONSE` and a
message that names it.
Python has `Session.hessian`, `Session.polarizability`, and
`CPMDCUnsupportedResponse`.
`tools/opencpmd_response_isolated.patch` and `tools/opencpmd_embed_response.patch`
have to be applied to the OpenCPMD tree.
