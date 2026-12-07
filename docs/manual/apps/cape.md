# cape

`cape` adds convective diagnostics to an existing global meteorological
netCDF file, using MPTRAC's meteorological preprocessing.

```bash
./cape <ctl> <met.nc>
```

Use a control file that enables CAPE calculation (`MET_CAPE=1`).
The tool writes `CAPE_MPT` and `CIN_MPT` in J/kg and `PEL_MPT`
(equilibrium-level pressure) in hPa. The input file is modified in place;
work on a copy if the original needs to be preserved. The input must
have compatible time, latitude and longitude dimensions.
