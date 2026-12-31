`tools/check_snapper.sh` and `tests/test_check_snapper.py` now check that a
`snapper-fmt` or `snapper` executable on `PATH` supports `--native` and
`--stdin-filepath` before invoking it.
This avoids collisions with unrelated `snapper` binaries such as the btrfs
snapshot manager or older `snapper-fmt` releases.
