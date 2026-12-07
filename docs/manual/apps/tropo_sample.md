# tropo_sample

`tropo_sample` interpolates tropopause data to particle times and horizontal
positions. It writes the input particle records followed by interpolated
tropopause height, pressure, temperature, water vapor and ozone, and
corresponding local standard deviations. Input particles must be ordered
by nondecreasing time.

```bash
./tropo_sample <ctl> <sample.tab> <tropo.nc> <var> <atm_in>
```

The type of tropopause information to be extracted is selected with the
\<var\> argument. This argument is the variable prefix used in the
NetCDF file created by [tropo](tropo.md). The following prefixes are
available:

| parameter | description |
| :--------- | :----------- |
| `clp` | cold point tropopause |
| `wmo_1st` | WMO first lapse rate tropopause |
| `wmo_2nd` | WMO second lapse rate tropopause |
| `dyn` | dynamical tropopause |

For example, using `dyn` samples the variables `dyn_z`, `dyn_p`,
`dyn_t`, and, if available in the file, `dyn_q` and `dyn_o3`.

The following configuration parameters are effective in tropo_sample:

| parameter |  purpose | default |
| :--------- | :-------- | --------: |
| TROPO_SAMPLE_METHOD | Interpolation method: 1 for linear, otherwise nearest neighbor | 1 |
