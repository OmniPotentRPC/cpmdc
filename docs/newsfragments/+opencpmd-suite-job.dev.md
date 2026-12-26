Two new CI jobs run the tests that `opencpmd-embed` does not run against
OpenCPMD, and fail when a test skips for a reason that they do not list.
`opencpmd-suite` runs the Meson tests and `opencpmd-python` the pytest files.
Before, most of these tests met OpenCPMD only on the machines of contributors.
The time limits of the slowest ones are longer in that build.
Some limits stopped a run that was slow but correct.
