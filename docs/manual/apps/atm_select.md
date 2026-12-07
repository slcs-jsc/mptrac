# atm_select

`atm_select` extracts and combines selected particles from one or more
particle files into a single output file.

```bash
./atm_select <ctl> <atm_select> <atm1> [<atm2> ...]
```

Set selection parameters in the control file. All trailing arguments
are treated as input file names.

| parameter | purpose  | default |
| :--- | :----------- | -----------:
| SELECT_STRIDE | select every i-th data point |  1 |
| SELECT_IP0 | First zero-based record index | -999 | 
| SELECT_IP1 | Last zero-based record index | -999 |
| SELECT_IDX0 | Minimum stored particle ID | -999 |
| SELECT_IDX1 | Maximum stored particle ID | -999 |
| SELECT_THETA0 | Potential temperature range start [K] | 0 |
| SELECT_THETA1 | Potential temperature range end [K] | 0 |
| SELECT_T0 | set time range start [s] | 0 |
| SELECT_T1 | set time range end [s] | 0 |
| SELECT_Z0 | set altitude range start [km] | 0 |
| SELECT_Z1 | set altitude range end [km] | 0 |
| SELECT_LON0 | set longitude range start [deg] | 0 |
| SELECT_LON1 | set longitude range end [deg] | 0 |
| SELECT_LAT0 | set latitude range start [deg] | 0 |
| SELECT_LAT1 | set latitude range end [deg] | 0 |
| SELECT_R0 | set radius range start [km] | 0 |
| SELECT_R1 | set radius range end [km] | 0 |
| SELECT_RLON | set station longitude [deg] | 0 |
| SELECT_RLAT | set station latitude [deg] | 0 |

Negative record-index bounds select the corresponding file endpoint.
The stored-ID filter requires `idx` and two nonnegative bounds.
Potential-temperature filtering requires `theta` or `t`.
Equal time, altitude, potential temperature, horizontal-coordinate or
radius bounds disable the corresponding filter. Increasing bounds select
inside the interval; reversed bounds select outside it (useful for
longitude intervals crossing the dateline). Record bounds and stride
apply to each input file; use a positive stride.
The particle ID is distinct from its position in the file.
