`cpmdc_session_configure` and `cpmdc_session_create_from_config` accept a config
with an empty list, such as `args = []` on a directive or `cell = []`.
Before, they returned an error: `CPMDParams serialization failed` or
`CPMDParams deck render failed`.
