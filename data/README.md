# MPTRAC auxiliary data

This directory contains atmospheric composition climatologies, photolysis
lookup tables, trace-gas time series, and coastline coordinates distributed
with MPTRAC. These are auxiliary model inputs and visualization data, not
meteorological forcing files or simulation output.

## Atmospheric composition climatologies

| Files | Contents and source |
| --- | --- |
| `cams_H2O2.nc`, `cams_O3.nc`, `cams_OH.nc` | Hydrogen peroxide, ozone, and hydroxyl radical climatologies from the Copernicus Atmosphere Monitoring Service (CAMS). |
| `clams_radical_species.nc` | Radical species concentrations from the Chemical Lagrangian Model of the Stratosphere (CLaMS). |
| `clams_radical_species_vmr.nc` | CLaMS radical species concentrations converted to volume mixing ratios, including OH, HO2, and O(1D) as expected by MPTRAC. |
| `flexpart_OH.nc` | Alternative hydroxyl radical climatology associated with the FLEXPART Lagrangian dispersion model. |
| `gozcards_H2O.nc`, `gozcards_HCl.nc`, `gozcards_HNO3.nc`, `gozcards_N2O.nc`, `gozcards_O3.nc` | Water vapor, hydrogen chloride, nitric acid, nitrous oxide, and ozone climatologies derived from the Global OZone Chemistry And Related trace gas Data records for the Stratosphere (GOZCARDS). |

The MPTRAC zonal-mean climatology reader expects 12 monthly fields on a
latitude-pressure grid, with pressure in hPa, latitude in degrees, and
species volume mixing ratios in ppv (dimensionless). The concentration
version of the CLaMS radical data is not interchangeable with its VMR
version without conversion.

The default composition inputs are the CLaMS VMR file for OH, HO2 and
O(1D), CAMS H2O2, and GOZCARDS HNO3. The corresponding
`CLIM_*_FILENAME` control parameters allow alternative compatible inputs.
These prescribed fields support chemical and deposition parameterizations;
they do not represent instantaneous atmospheric composition.

The [model physics documentation](../docs/manual/model-physics.md)
describes the use of climatologies and refers to Pommrich et al. (2014)
for the OH climatology.

## Photolysis lookup tables

| File | Contents and source |
| --- | --- |
| `clams_photolysis_rates.nc` | Photolysis rates from CLaMS; default input selected by `CLIM_PHOTO`. |
| `tuv_photolysis_rates.nc` | Alternative photolysis rates associated with the Tropospheric Ultraviolet and Visible (TUV) radiation model. |

The photolysis reader expects lookup tables of reaction frequencies
(s^-1) as functions of pressure (hPa), solar zenith angle (radians),
and total-column ozone (Dobson units). The model uses these tables
for prescribed photochemical loss and related chemistry calculations.

## Trace-gas time series

The following ASCII tables are derived from NOAA Global Monitoring
Laboratory (GML) trace-gas records. Each row contains a decimal year
and a dimensionless volume mixing ratio (ppv). The listed intervals
are the first and last timestamps in the bundled files, not necessarily
the full coverage of the original NOAA products.

| File | Species | First year | Last year | Records |
| --- | --- | ---: | ---: | ---: |
| `noaa_gml_ccl4.tab` | Carbon tetrachloride (CCl4) | 1989.21 | 2022.88 | 405 |
| `noaa_gml_cfc11.tab` | CFC-11 | 1977.62 | 2023.04 | 546 |
| `noaa_gml_cfc12.tab` | CFC-12 | 1977.71 | 2023.04 | 545 |
| `noaa_gml_n2o.tab` | Nitrous oxide (N2O) | 1977.88 | 2023.21 | 542 |
| `noaa_gml_sf6.tab` | Sulfur hexafluoride (SF6) | 1994.96 | 2023.21 | 340 |

These files can provide prescribed tracer boundary mixing ratios via
the `CLIM_*_TIMESERIES` control parameters. They are static snapshots,
not automatically updated NOAA records.

## Coastline data

`wcl.tab` contains world coastline coordinates as longitude and latitude
in degrees, with blank lines separating line segments. It is used for
map plotting, for example in [projects/example](../projects/example/),
and is not an input to the transport calculations.

## Provenance and inspection

The source families above are identified from the filenames, repository
history, model documentation and input readers. Exact original product
versions, averaging periods, preprocessing procedures, and the original
coastline dataset are not fully documented in the repository. Do not
infer these details or source-specific redistribution terms from the
filenames alone. Consult the original providers and any available file
metadata before using or replacing these data in scientific applications.

Use `ncdump -h <file.nc>` to inspect netCDF dimensions, variables and
attributes. The reader implementations in [src/mptrac.c](../src/mptrac.c)
define the expected input conventions. Meteorological test data are
documented separately in [tests/README.md](../tests/README.md).
