# atm_conv

`atm_conv` converts particle data between supported file formats.

```bash
./atm_conv <ctl> <atm_in> <atm_in_type> <atm_out> <atm_out_type>
```

The two type arguments are numeric format identifiers (0–4); see
[particle data](../model-output-data.md#particle-data) for the format table.
The control file defines the particle quantities. For CLaMS position
output (type 4), configure `zeta` in diabatic mode or `zeta_d` otherwise,
as described there. For CLaMS
trajectory output (type 3), also set `ATM_TYPE_OUT = 3` and the snapshot
time in `T_STOP` in the control file. Type 4 is preferable when only a
position snapshot is needed.

For example, convert ASCII particle data to netCDF:

```bash
./atm_conv atm_conv.ctl input.tab 0 output.nc 2
```
