A deck with `LINEAR RESPONSE` and `&RESP RAMAN` returns the polarizability with every evaluation, and `&RESP PHONON` sets the numerics of the calls that ask for the Hessian.
The embedded setup did not read `&RESP`, and the default Poisson solver of an isolated cell stopped the evaluation.
