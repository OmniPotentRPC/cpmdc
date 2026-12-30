`tests/test_installed_runpath.py` passes `-Dbindir=bin` for `nested-libdir` so
`meson setup --reconfigure` on Meson `< 1.11` does not retain the previous
layout's absolute `bindir`.
