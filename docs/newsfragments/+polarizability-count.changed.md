`CPMDCPropertySnapshot.polarizability_count` is 9 when an evaluation computed the polarizability and 0 otherwise, and `PotentialResult.polarizability` is empty when it is 0.
Both held nine zeros after every evaluation.
`propParams.polarizability` asks each evaluation for the polarizability.
It no longer writes `POLARIZABILITY` into `&PROP`, which OpenCPMD uses in a `PROPERTIES` run only.
