`case_env` sets `OMPI_MCA_btl` to `self,vader` for the two-rank LAMMPS cases.
The value applies only when the caller has not set that variable.
`OMPI_MCA_pml` stays `ob1` under the same rule.
The cases run on one host and need only shared memory.
Naming the `sm` BTL aborts on Open MPI 4, where that BTL is `vader`.
Open MPI 5 accepts `vader` as an alias of its `sm` BTL.
