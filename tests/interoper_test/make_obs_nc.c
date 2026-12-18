/* Convert the small ASCII sample observations to the read_obs_nc format. */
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

  if (argc != 3 && argc != 4) {
    fprintf(stderr, "Usage: make_obs_nc input.tab output.nc [--descending]\n");
    return EXIT_FAILURE;
  }
  if (argc == 4 && strcmp(argv[3], "--descending") != 0)
    return EXIT_FAILURE;

  FILE *in = fopen(argv[1], "r");
  if (in == NULL)
    return EXIT_FAILURE;
  double values[5][8];
  int nobs = 0;
  char line[256];
  while (fgets(line, sizeof(line), in)) {
    double v[5];
    if (sscanf(line, "%lf %lf %lf %lf %lf", &v[0], &v[1], &v[2], &v[3],
	       &v[4]) != 5)
      continue;
    if (nobs >= 8)
      return EXIT_FAILURE;
    for (int j = 0; j < 5; j++)
      values[j][nobs] = v[j];
    nobs++;
  }
  fclose(in);
  if (nobs != 2)
    return EXIT_FAILURE;
  if (argc == 4)
    values[0][0] = values[0][1] + 1;

  const char *names[5] = { "time", "alt", "lon", "lat", "obs" };
  const char *units[5] = {
    "seconds since 2000-01-01 00:00:00 UTC", "km", "degrees_east",
    "degrees_north", "K"
  };
  int ncid, dimid, varid[5];
  CHECK(nc_create(argv[2], NC_NETCDF4, &ncid));
  CHECK(nc_def_dim(ncid, "nobs", (size_t) nobs, &dimid));
  for (int j = 0; j < 5; j++) {
    CHECK(nc_def_var(ncid, names[j], NC_DOUBLE, 1, &dimid, &varid[j]));
    CHECK(nc_put_att_text(ncid, varid[j], "units", strlen(units[j]), units[j]));
  }
  CHECK(nc_enddef(ncid));
  for (int j = 0; j < 5; j++)
    CHECK(nc_put_var_double(ncid, varid[j], values[j]));
  CHECK(nc_close(ncid));
  return EXIT_SUCCESS;
}
