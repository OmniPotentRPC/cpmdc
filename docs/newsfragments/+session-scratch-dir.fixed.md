Each session and one-shot evaluation now isolates CPMD's working directory in a
private temporary directory under `TMPDIR` (or `/tmp`) when neither
`permanentDir` nor `scratchDir` is set and the deck does not read host-directory
files (`RESTART`, a relative `FILEPATH`, or `EXTERNAL POTENTIAL`), removing it
when the session is destroyed or the one-shot returns so `LocalError-*.log` and
Fortran unit files do not clutter the host working directory.
