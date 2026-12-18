/* Focused physical and packed-netCDF checks using the current MPTRAC build. */
#include "../../src/mptrac.h"

#define CHECK(call) do { \
    const int status = (call); \
    if (status != NC_NOERR) { \
      fprintf(stderr, "%s: %s\n", #call, nc_strerror(status)); \
      return EXIT_FAILURE; \
    } \
  } while (0)
#define REQUIRE(condition) do { \
    if (!(condition)) { \
      fprintf(stderr, "Failed: %s\n", #condition); \
      return EXIT_FAILURE; \
    } \
  } while (0)

int main(int argc, char **argv) {

  if (argc != 2 && argc != 3)
    return EXIT_FAILURE;
  const int invalid = argc == 3 && strcmp(argv[2], "invalid") == 0;
  if (argc == 3 && !invalid)
    return EXIT_FAILURE;

  ctl_t *ctl = calloc(1, sizeof(*ctl));
  met_t *met = calloc(1, sizeof(*met));
  REQUIRE(ctl != NULL && met != NULL);
  met->nx = 5;
  met->ny = 4;
  met->np = 2;
  ctl->met_nc_scale = 1;

  if (!invalid) {
    int ncid, time_dim, lev_dim, lat_dim, lon_dim, sp_var, t_var;
    int dims2[3] = { 0, 0, 0 };
    int dims3[4] = { 0, 0, 0, 0 };
    const short fill = -32767, missing = -32766;
    const float sp_scale = 0.5f, sp_offset = 900.f;
    const float t_scale = 0.1f, t_offset = 200.f;
    short sp[20], t[40];
    for (int i = 0; i < 20; i++)
      sp[i] = (short) (100 + i);
    for (int i = 0; i < 40; i++)
      t[i] = (short) (200 + i);
    sp[0] = t[0] = fill;
    sp[1] = t[1] = missing;

    CHECK(nc_create(argv[1], NC_NETCDF4, &ncid));
    CHECK(nc_def_dim(ncid, "time", 1, &time_dim));
    CHECK(nc_def_dim(ncid, "lev", 2, &lev_dim));
    CHECK(nc_def_dim(ncid, "lat", 4, &lat_dim));
    CHECK(nc_def_dim(ncid, "lon", 5, &lon_dim));
    dims2[0] = time_dim; dims2[1] = lat_dim; dims2[2] = lon_dim;
    dims3[0] = time_dim; dims3[1] = lev_dim;
    dims3[2] = lat_dim; dims3[3] = lon_dim;
    CHECK(nc_def_var(ncid, "sp", NC_SHORT, 3, dims2, &sp_var));
    CHECK(nc_def_var(ncid, "t", NC_SHORT, 4, dims3, &t_var));
    for (int j = 0; j < 2; j++) {
      const int varid = j == 0 ? sp_var : t_var;
      const float scale = j == 0 ? sp_scale : t_scale;
      const float offset = j == 0 ? sp_offset : t_offset;
      CHECK(nc_put_att_short(ncid, varid, "_FillValue", NC_SHORT, 1, &fill));
      CHECK(nc_put_att_short(ncid, varid, "missing_value", NC_SHORT, 1,
		     &missing));
      CHECK(nc_put_att_float(ncid, varid, "scale_factor", NC_FLOAT, 1,
		     &scale));
      CHECK(nc_put_att_float(ncid, varid, "add_offset", NC_FLOAT, 1,
		     &offset));
    }
    CHECK(nc_enddef(ncid));
    CHECK(nc_put_var_short(ncid, sp_var, sp));
    CHECK(nc_put_var_short(ncid, t_var, t));
    CHECK(nc_close(ncid));
  }

  int ncid;
  CHECK(nc_open(argv[1], NC_NOWRITE, &ncid));
  if (invalid)
    ctl->met_convention = 1;
  REQUIRE(read_met_nc_2d(ncid, (const char *const[]) { "sp" }, 1, ctl, met,
			 NULL, met->ps, 1.f, 1));
  if (invalid)
    return EXIT_FAILURE;
  REQUIRE(isnan(met->ps[0][0]) && isnan(met->ps[1][0]));
  REQUIRE(fabs(met->ps[2][0] - 951.f) < 1e-5);
  REQUIRE(fabs(met->ps[4][3] - 959.5f) < 1e-5);
  REQUIRE(read_met_nc_3d(ncid, (const char *const[]) { "t" }, 1, ctl, met,
			 NULL, met->t, 1.f));
  REQUIRE(isnan(met->t[0][0][0]) && isnan(met->t[1][0][0]));
  REQUIRE(fabs(met->t[2][0][0] - 220.2f) < 1e-4);
  REQUIRE(fabs(met->t[4][3][1] - 223.9f) < 1e-4);
  CHECK(nc_close(ncid));

  const double temperatures[3] = { 220., 280., 310. };
  const double vapor[3] = { 0., 0.001, 0.02 };
  for (int i = 0; i < 3; i++) {
    const double t0 = temperatures[i];
    const double q = (18.01528 / 28.9644) * fmax(vapor[i], 1e-7);
    const double r = q / (1. - q);
    const double rd = 1000. * 8.3144598 / 28.9644;
    const double expected = 1000. * (9.80665 / 1003.5)
      * (1. + 2501000. * r / (rd * t0))
      / (1. + 2501000. * 2501000. * r * (18.01528 / 28.9644)
	 / (1003.5 * rd * t0 * t0));
    REQUIRE(fabs(lapse_rate(t0, vapor[i]) - expected) < 1e-10);
  }
  REQUIRE(lapse_rate(310., 0.02) < lapse_rate(310., 0.));

  ctl->met_detrend = 13000.;
  const double lon[5] = { 0., 72., 144., 216., 288. };
  const double lat[4] = { -45., -15., 15., 45. };
  for (int ix = 0; ix < met->nx; ix++) {
    met->lon[ix] = lon[ix];
    for (int iy = 0; iy < met->ny; iy++) {
      met->lat[iy] = lat[iy];
      for (int ip = 0; ip < met->np; ip++) {
	met->t[ix][iy][ip] = 280.f;
	met->u[ix][iy][ip] = 0.f;
	met->v[ix][iy][ip] = 0.f;
	met->w[ix][iy][ip] = 0.f;
      }
    }
  }
  met->u[2][1][0] = 100.f;
  read_met_detrend(ctl, met);

  /* The longitude stencil covers all five columns; the latitude stencil
     clips at the edges. An impulse has a known Gaussian background. */
  const double pi = acos(-1.);
  const double sigma = ctl->met_detrend / 2.355;
  for (int ix = 0; ix < met->nx; ix++)
    for (int iy = 0; iy < met->ny; iy++) {
      double sum = 0.;
      for (int jx = 0; jx < met->nx; jx++)
	for (int jy = MAX(iy - 2, 0); jy <= MIN(iy + 2, met->ny - 1); jy++) {
	  const double a = lat[iy] * pi / 180.;
	  const double b = lat[jy] * pi / 180.;
	  const double c = (lon[ix] - lon[jx]) * pi / 180.;
	  const double chord2 = 2. * 6367.421 * 6367.421
	    * (1. - sin(a) * sin(b) - cos(a) * cos(b) * cos(c));
	  sum += exp(-chord2 / (2. * sigma * sigma));
	}
      const double a = lat[iy] * pi / 180.;
      const double b = lat[1] * pi / 180.;
      const double c = (lon[ix] - lon[2]) * pi / 180.;
      const double chord2 = 2. * 6367.421 * 6367.421
	* (1. - sin(a) * sin(b) - cos(a) * cos(b) * cos(c));
      const double background = 100. * exp(-chord2 / (2. * sigma * sigma)) / sum;
      const double expected = (ix == 2 && iy == 1 ? 100. : 0.) - background;
      REQUIRE(fabs(met->u[ix][iy][0] - expected) < 1e-4);
      for (int ip = 0; ip < met->np; ip++) {
	REQUIRE(fabs(met->t[ix][iy][ip]) < 1e-4);
	REQUIRE(met->v[ix][iy][ip] == 0.f && met->w[ix][iy][ip] == 0.f);
      }
    }

  free(met);
  free(ctl);
  puts("Packed meteorology, moist lapse rate, and detrending passed.");
  return EXIT_SUCCESS;
}
