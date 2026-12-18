/* Check the 2x2 netCDF inventory against the one-cell ASCII reference and
 * the independently conserved airborne plus deposited activity budget. */
#include <math.h>
#include <netcdf.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(call) do { \
    const int status = (call); \
    if (status != NC_NOERR) { \
      fprintf(stderr, "%s: %s\n", #call, nc_strerror(status)); \
      return EXIT_FAILURE; \
    } \
  } while (0)

int main(int argc, char **argv) {

  if (argc != 4) {
    fprintf(stderr, "Usage: check_depo_nc depo.nc depo.tab atm.tab\n");
    return EXIT_FAILURE;
  }

  FILE *in = fopen(argv[2], "r");
  if (in == NULL)
    return EXIT_FAILURE;
  char line[512];
  double ascii_time = 0, ascii_lon = 0, ascii_lat = 0, ascii_area = 0;
  double ascii[4] = { 0 };
  int rows = 0;
  while (fgets(line, sizeof(line), in))
    if (sscanf(line, "%lf %lf %lf %lf %lf %lf %lf %lf", &ascii_time,
	       &ascii_lon, &ascii_lat, &ascii_area, &ascii[0], &ascii[1],
	       &ascii[2], &ascii[3]) == 8)
      rows++;
  fclose(in);
  if (rows != 1 || ascii_time != 360547380 || ascii_lon != -82.5
      || ascii_lat != 12.5 || ascii_area <= 0)
    return EXIT_FAILURE;

  in = fopen(argv[3], "r");
  if (in == NULL)
    return EXIT_FAILURE;
  double airborne[4] = { 0 };
  rows = 0;
  while (fgets(line, sizeof(line), in)) {
    double time, z, lon, lat, rn, pb, be, cs, iodine;
    if (sscanf(line, "%lf %lf %lf %lf %lf %lf %lf %lf %lf", &time, &z,
	       &lon, &lat, &rn, &pb, &be, &cs, &iodine) != 9)
      continue;
    if (time != ascii_time)
      return EXIT_FAILURE;
    airborne[0] += pb;
    airborne[1] += be;
    airborne[2] += cs;
    airborne[3] += iodine;
    rows++;
  }
  fclose(in);
  if (rows != 3)
    return EXIT_FAILURE;

  int ncid, dimid[3], varid, ndims, vardims[NC_MAX_VAR_DIMS];
  size_t len;
  nc_type type;
  const char *dims[3] = { "time", "lat", "lon" };
  const size_t lengths[3] = { 1, 2, 2 };
  CHECK(nc_open(argv[1], NC_NOWRITE, &ncid));
  for (int j = 0; j < 3; j++) {
    CHECK(nc_inq_dimid(ncid, dims[j], &dimid[j]));
    CHECK(nc_inq_dimlen(ncid, dimid[j], &len));
    if (len != lengths[j])
      return EXIT_FAILURE;
  }

  const char *coord[4] = { "time", "lat", "lon", "area" };
  const char *coord_unit[4] = {
    "seconds since 2000-01-01 00:00:00 UTC", "degrees_north",
    "degrees_east", "m**2"
  };
  for (int j = 0; j < 4; j++) {
    CHECK(nc_inq_varid(ncid, coord[j], &varid));
    CHECK(nc_inq_var(ncid, varid, NULL, &type, &ndims, vardims, NULL));
    if (type != NC_DOUBLE || ndims != 1 || vardims[0] != dimid[j == 3 ? 1 : j])
      return EXIT_FAILURE;
    CHECK(nc_inq_attlen(ncid, varid, "units", &len));
    if (len >= 128)
      return EXIT_FAILURE;
    char unit[128];
    CHECK(nc_get_att_text(ncid, varid, "units", unit));
    unit[len] = '\0';
    if (strcmp(unit, coord_unit[j]) != 0)
      return EXIT_FAILURE;
  }

  double time[1], lat[2], lon[2], area[2];
  CHECK(nc_inq_varid(ncid, "time", &varid));
  CHECK(nc_get_var_double(ncid, varid, time));
  CHECK(nc_inq_varid(ncid, "lat", &varid));
  CHECK(nc_get_var_double(ncid, varid, lat));
  CHECK(nc_inq_varid(ncid, "lon", &varid));
  CHECK(nc_get_var_double(ncid, varid, lon));
  CHECK(nc_inq_varid(ncid, "area", &varid));
  CHECK(nc_get_var_double(ncid, varid, area));
  if (time[0] != ascii_time || lon[0] != -82.75 || lon[1] != -82.25
      || lat[0] != 12.25 || lat[1] != 12.75)
    return EXIT_FAILURE;
  const double pi = acos(-1.0);
  for (int iy = 0; iy < 2; iy++) {
    const double expected = 0.25 * pow(6367.421e3 * pi / 180.0, 2)
      * cos(lat[iy] * pi / 180.0);
    if (fabs(area[iy] - expected) > 1e-12 * expected)
      return EXIT_FAILURE;
  }

  const char *fields[4] = {
    "depo_pb210", "depo_be7", "depo_cs137", "depo_i131"
  };
  for (int j = 0; j < 4; j++) {
    CHECK(nc_inq_varid(ncid, fields[j], &varid));
    CHECK(nc_inq_var(ncid, varid, NULL, &type, &ndims, vardims, NULL));
    if (type != NC_DOUBLE || ndims != 3 || vardims[0] != dimid[0]
        || vardims[1] != dimid[1] || vardims[2] != dimid[2])
      return EXIT_FAILURE;
    CHECK(nc_inq_attlen(ncid, varid, "units", &len));
    if (len != strlen("Bq m**-2"))
      return EXIT_FAILURE;
    char unit[16];
    CHECK(nc_get_att_text(ncid, varid, "units", unit));
    unit[len] = '\0';
    if (strcmp(unit, "Bq m**-2") != 0)
      return EXIT_FAILURE;
    double field[4];
    CHECK(nc_get_var_double(ncid, varid, field));
    if (field[0] != 0 || field[1] <= 0 || field[2] != 0 || field[3] != 0)
      return EXIT_FAILURE;
    const double deposited = field[1] * area[0];
    const double ascii_deposited = ascii[j] * ascii_area;
    if (fabs(deposited - ascii_deposited) > 1e-5 * deposited
        || fabs(deposited + airborne[j] - 2500) > 1e-6)
      return EXIT_FAILURE;
  }
  CHECK(nc_close(ncid));
  puts("NetCDF deposition dimensions, orientation, units, and budgets passed.");
  return EXIT_SUCCESS;
}
