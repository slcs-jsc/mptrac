# met_conv

`met_conv` converts meteorological data between supported file formats.

```bash
./met_conv <ctl> <met_in> <met_in_type> <met_out> <met_out_type>
```

The input and output types are numeric identifiers from the
[meteorological format table](../meteorological-input-data.md#input-files-and-configuration).
GRIB (type 6) is supported only as input with an ecCodes-enabled build.
The other formats can be used for input and output, subject to the
compiled compression backends. The control file configures preprocessing
and compression settings.

Example: convert netCDF to Zstandard-compressed meteorological data:

```bash
./met_conv trac.ctl era5_2017_01_08_17.nc 0 era5_2017_01_08_17.zstd 4
```

See [building from source](../building.md) for optional compression
backends. Conversion does not preserve native model-level fields; keep
the original netCDF files for native-level advection workflows.
