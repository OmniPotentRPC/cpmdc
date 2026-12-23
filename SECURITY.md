# Security policy

## Supported versions

| Version | Supported |
| ------- | --------- |
| Newest `vX.Y.Z` tag on `main` | Yes |
| Older versions | No; please upgrade to the newest tag |

## Reporting a vulnerability

Please do not open a public GitHub issue for a vulnerability that has no fix.

1. Email the maintainer, Rohit Goswami, at rgoswami@ieee.org, or
2. use GitHub's private vulnerability reporting if it is enabled for this
   repository.

Include the affected tag or commit, the platform, the OpenCPMD revision, and a
small reproducer.

## Security boundary

`cpmdc` runs OpenCPMD inside the calling process.
A `CPMDParams` message can carry further CPMD input text and the names of
pseudopotential and restart files.
A message from an untrusted source is therefore as dangerous as an untrusted
CPMD input file.
