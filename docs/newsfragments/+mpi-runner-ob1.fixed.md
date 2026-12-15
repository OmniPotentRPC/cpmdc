`tests/run_mpi_test.py` starts Meson MPI tests with `OMPI_MCA_pml` set to `ob1`.
It sets `OMPI_MCA_btl` to `self,vader`, so the ranks talk over shared memory.
Each value applies only when the caller has not set that variable.
The launcher passes those values with `mpirun --mca`.
On a GitHub runner with the Azure MANA NIC, UCX cannot open `mana_0`.
`pml_ucx` then aborts in `MPI_Allreduce`.
The tests run on one host and need only shared memory.
Open MPI 5 accepts `vader` as an alias of its `sm` BTL.
Open MPI 4 has no working `sm` BTL and aborts when it is named.
