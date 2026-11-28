/*
  This file is part of MPTRAC.
  
  MPTRAC is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.
  
  MPTRAC is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.
  
  You should have received a copy of the GNU General Public License
  along with MPTRAC. If not, see <http://www.gnu.org/licenses/>.
  
  Copyright (C) 2013-2026 Forschungszentrum Juelich GmbH
*/

/*! 
  \file
  Create atmospheric data file with initial air parcel positions.
*/

#include "mptrac.h"

/* ------------------------------------------------------------
   Functions...
   ------------------------------------------------------------ */

/*! Print command-line help. */
void usage(
  void);

/* ------------------------------------------------------------
   Main...
   ------------------------------------------------------------ */

int main(
  int argc,
  char *argv[]) {

  ctl_t *ctl;

  cache_t *cache;

  clim_t *clim;

  atm_t *atm;

  depo_t *depo;

  met_t *met0, *met1;

  dd_t *dd;

  /* Print usage information... */
  USAGE;

  /* Check arguments... */
  if (argc < 3)
    ERRMSG("Missing or invalid command-line arguments.\n\n"
	   "Usage: atm_init <ctl> <atm_out> [KEY VALUE ...]\n\n"
	   "Use -h for full help.");

  /* Allocate... */
  mptrac_alloc(&ctl, &cache, &clim, &met0, &met1, &atm, &depo, &dd);

  /* Read control parameters... */
  mptrac_read_ctl(argv[1], argc, argv, ctl);
  const int ens =
    (int) scan_ctl(argv[1], argc, argv, "INIT_ENS", -1, "0", NULL);
  const double t0 = scan_ctl(argv[1], argc, argv, "INIT_T0", -1, "0", NULL);
  const double t1 = scan_ctl(argv[1], argc, argv, "INIT_T1", -1, "0", NULL);
  const double dt = scan_ctl(argv[1], argc, argv, "INIT_DT", -1, "1", NULL);
  const double z0 = scan_ctl(argv[1], argc, argv, "INIT_Z0", -1, "0", NULL);
  const double z1 = scan_ctl(argv[1], argc, argv, "INIT_Z1", -1, "0", NULL);
  const double dz = scan_ctl(argv[1], argc, argv, "INIT_DZ", -1, "1", NULL);
  const double relz0 =
    scan_ctl(argv[1], argc, argv, "INIT_RELZ0", -1, "-999", NULL);
  const double relz1 =
    scan_ctl(argv[1], argc, argv, "INIT_RELZ1", -1, "-999", NULL);
  const double drelz =
    scan_ctl(argv[1], argc, argv, "INIT_DRELZ", -1, "1", NULL);
  const int random_relz =
    (int) scan_ctl(argv[1], argc, argv, "INIT_RANDOM_RELZ", -1, "0", NULL);
  const int use_relz = (relz0 > -900.0 || relz1 > -900.0);
  const double lon0 =
    scan_ctl(argv[1], argc, argv, "INIT_LON0", -1, "0", NULL);
  const double lon1 =
    scan_ctl(argv[1], argc, argv, "INIT_LON1", -1, "0", NULL);
  const double dlon =
    scan_ctl(argv[1], argc, argv, "INIT_DLON", -1, "1", NULL);
  const double lat0 =
    scan_ctl(argv[1], argc, argv, "INIT_LAT0", -1, "0", NULL);
  const double lat1 =
    scan_ctl(argv[1], argc, argv, "INIT_LAT1", -1, "0", NULL);
  const double dlat =
    scan_ctl(argv[1], argc, argv, "INIT_DLAT", -1, "1", NULL);
  const double st = scan_ctl(argv[1], argc, argv, "INIT_ST", -1, "0", NULL);
  const double sz = scan_ctl(argv[1], argc, argv, "INIT_SZ", -1, "0", NULL);
  const double slon =
    scan_ctl(argv[1], argc, argv, "INIT_SLON", -1, "0", NULL);
  const double slat =
    scan_ctl(argv[1], argc, argv, "INIT_SLAT", -1, "0", NULL);
  const double sx = scan_ctl(argv[1], argc, argv, "INIT_SX", -1, "0", NULL);
  const double ut = scan_ctl(argv[1], argc, argv, "INIT_UT", -1, "0", NULL);
  const double uz = scan_ctl(argv[1], argc, argv, "INIT_UZ", -1, "0", NULL);
  const double ulon =
    scan_ctl(argv[1], argc, argv, "INIT_ULON", -1, "0", NULL);
  const double ulat =
    scan_ctl(argv[1], argc, argv, "INIT_ULAT", -1, "0", NULL);
  const int even =
    (int) scan_ctl(argv[1], argc, argv, "INIT_EVENLY", -1, "0", NULL);
  const int col_mass =
    (int) scan_ctl(argv[1], argc, argv, "INIT_COL_MASS", -1, "0", NULL);
  const int well_mixed =
    (int) scan_ctl(argv[1], argc, argv, "INIT_WELL_MIXED", -1, "0", NULL);
  const int rep =
    (int) scan_ctl(argv[1], argc, argv, "INIT_REP", -1, "1", NULL);
  const int init_np =
    (int) scan_ctl(argv[1], argc, argv, "INIT_NP", -1, "0", NULL);
  const double m = scan_ctl(argv[1], argc, argv, "INIT_MASS", -1, "0", NULL);
  const double vmr = scan_ctl(argv[1], argc, argv, "INIT_VMR", -1, "0", NULL);
  const double bellrad =
    scan_ctl(argv[1], argc, argv, "INIT_BELLRAD", -1, "0", NULL);
  const int idx_offset =
    (int) scan_ctl(argv[1], argc, argv, "INIT_IDX_OFFSET", -1, "0", NULL);

  /* Check arguments... */
  if (ctl->met_coord_type != 0 && even)
    ERRMSG("INIT_EVENLY is only supported for lat/lon grids");
  if (ctl->met_coord_type != 0 && bellrad > 0)
    ERRMSG("INIT_BELLRAD is only supported for lat/lon grids");
  if (rep <= 0)
    ERRMSG("INIT_REP must be positive!");
  if (init_np < 0 || init_np > NP)
    ERRMSG("INIT_NP must be between 0 and NP!");
  if (!isfinite(dt) || dt <= 0 || !isfinite(dlon) || dlon <= 0
      || !isfinite(dlat) || dlat <= 0)
    ERRMSG("INIT_DT, INIT_DLON, and INIT_DLAT must be positive and finite!");
  if (t1 < t0 || lon1 < lon0 || lat1 < lat0
      || (use_relz ? relz1 < relz0 : z1 < z0))
    ERRMSG
      ("INIT time, vertical, longitude, and latitude ranges must be ascending!");
  if (well_mixed && ctl->met_coord_type != 0)
    ERRMSG("INIT_WELL_MIXED is only supported for lat/lon grids!");
  if (well_mixed && !even)
    ERRMSG("INIT_WELL_MIXED requires INIT_EVENLY=1!");
  if (well_mixed && !col_mass)
    ERRMSG("INIT_WELL_MIXED requires INIT_COL_MASS=1!");
  if (init_np > 0 && !well_mixed)
    ERRMSG("INIT_NP requires INIT_WELL_MIXED!");
  if (col_mass && (t1 != t0 || st > 0 || ut > 0))
    ERRMSG
      ("INIT_COL_MASS/INIT_WELL_MIXED require INIT_T0 == INIT_T1 and no time scattering!");
  if (use_relz && (z0 != 0.0 || z1 != 0.0))
    ERRMSG("INIT_RELZ0/INIT_RELZ1 cannot be combined with INIT_Z0/INIT_Z1!");
  if (use_relz && (relz0 <= -900.0 || relz1 <= -900.0))
    ERRMSG("INIT_RELZ0 and INIT_RELZ1 must both be set!");
  if (use_relz && (t1 != t0 || st > 0 || ut > 0))
    ERRMSG
      ("INIT_RELZ0/INIT_RELZ1 require INIT_T0 == INIT_T1 and no time scattering!");
  if (use_relz && random_relz && relz1 < relz0)
    ERRMSG("INIT_RELZ1 must be greater than or equal to INIT_RELZ0!");
  if (use_relz && !random_relz && drelz <= 0)
    ERRMSG("INIT_DRELZ must be positive!");
  if (!use_relz && dz <= 0)
    ERRMSG("INIT_DZ must be positive!");

  /* Read climatological data... */
  mptrac_read_clim(ctl, clim);

  /* Initialize random number generator... */
  gsl_rng_env_setup();
  gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);

  /* Get meteorological data for column-mass, well-mixed, and relative-PBL initialization... */
  double ptop = 0, dpcolmax = 0;
  if (col_mass || use_relz) {
    mptrac_get_met(ctl, clim, t0, &met0, &met1, dd);
    ptop = gsl_stats_min(met0->p, 1, (size_t) met0->np);
    double psmax = -1;
    for (int ix = 0; ix < met0->nx; ix++)
      for (int iy = 0; iy < met0->ny; iy++) {
	psmax = MAX(psmax, met0->ps[ix][iy]);
	psmax = MAX(psmax, met1->ps[ix][iy]);
      }
    dpcolmax = psmax - ptop;
  }

  /* Repeat the ordered release grid when INIT_NP needs more accepted particles. */
  long long ntry = 0;
  const long long ntrymax = init_np > 0 ? 1000000LL * init_np : 0;
  do {
    const double vert0 = use_relz ? relz0 : z0;
    const double vert1 = use_relz ? (random_relz ? relz0 : relz1) : z1;
    const double dvert = use_relz ? (random_relz ? 1.0 : drelz) : dz;
    for (double t = t0; t <= t1 && !(init_np > 0 && atm->np >= init_np);
	 t += dt)
      for (double vert = vert0;
	   vert <= vert1 && !(init_np > 0 && atm->np >= init_np);
	   vert += dvert)
	for (double lon = lon0;
	     lon <= lon1 && !(init_np > 0 && atm->np >= init_np); lon += dlon)
	  for (double lat = lat0;
	       lat <= lat1 && !(init_np > 0 && atm->np >= init_np);
	       lat += dlat)
	    for (int irep = 0;
		 irep < rep && !(init_np > 0 && atm->np >= init_np); irep++) {

	      if (atm->np >= NP)
		ERRMSG("Too many particles!");

	      /* Check number of attempts... */
	      if (init_np > 0 && ++ntry > ntrymax)
		ERRMSG
		  ("INIT_NP could not be reached by INIT_WELL_MIXED sampling!");

	      /* Set time... */
	      double rg = gsl_ran_gaussian_ziggurat(rng, st / 2.3548);
	      double ru = ut * (gsl_rng_uniform(rng) - 0.5);
	      atm->time[atm->np] = (t + rg + ru);

	      if (!use_relz) {
		/* Keep the legacy RNG order for absolute-height initialization. */
		rg = gsl_ran_gaussian_ziggurat(rng, sz / 2.3548);
		ru = uz * (gsl_rng_uniform(rng) - 0.5);
		atm->p[atm->np] = P(vert + rg + ru);
	      }

	      /* Set horizontal position... */
	      rg = gsl_ran_gaussian_ziggurat(rng, slon / 2.3548);
	      const double sx_coord =
		ctl->met_coord_type == 0 ? DX2DEG(sx, lat) : sx;
	      double rx = gsl_ran_gaussian_ziggurat(rng, sx_coord / 2.3548);
	      ru = ulon * (gsl_rng_uniform(rng) - 0.5);
	      atm->lon[atm->np] = (lon + rg + rx + ru);

	      /* Set ensemble index... */
	      if (ctl->qnt_ens >= 0)
		atm->q[ctl->qnt_ens][atm->np] = ens;

	      /* Apply cosine-latitude weighting... */
	      do {
		rg = gsl_ran_gaussian_ziggurat(rng, slat / 2.3548);
		const double sy_coord =
		  ctl->met_coord_type == 0 ? DY2DEG(sx) : sx;
		rx = gsl_ran_gaussian_ziggurat(rng, sy_coord / 2.3548);
		ru = ulat * (gsl_rng_uniform(rng) - 0.5);
		atm->lat[atm->np] = (lat + rg + rx + ru);
	      } while (even && gsl_rng_uniform(rng) >
		       fabs(cos(DEG2RAD(atm->lat[atm->np]))));

	      if (use_relz) {
		/* Relative-PBL initialization needs the final horizontal position first. */
		rg = gsl_ran_gaussian_ziggurat(rng, sz / 2.3548);
		ru = uz * (gsl_rng_uniform(rng) - 0.5);
		const double relz_sample =
		  random_relz ? relz0 + gsl_rng_uniform(rng) * (relz1 - relz0)
		  : vert;
		INTPOL_INIT;
		double ps, pbl;
		intpol_met_time_2d(met0, met0->ps, met1, met1->ps,
				   atm->time[atm->np], atm->lon[atm->np],
				   atm->lat[atm->np], &ps, ci, cw, 1);
		intpol_met_time_2d(met0, met0->pbl, met1, met1->pbl,
				   atm->time[atm->np], atm->lon[atm->np],
				   atm->lat[atm->np], &pbl, ci, cw, 1);
		if (ctl->qnt_ps >= 0)
		  atm->q[ctl->qnt_ps][atm->np] = ps;
		if (ctl->qnt_pbl >= 0)
		  atm->q[ctl->qnt_pbl][atm->np] = pbl;
		const double zsurf = Z(ps);
		const double zpbl = Z(pbl);
		const double depth = zpbl - zsurf;
		if (depth <= 0)
		  continue;
		atm->p[atm->np] = P(zsurf + (relz_sample + rg + ru) * depth);
	      }

	      /* Apply cosine bell (Williamson et al., 1992)... */
	      if (bellrad > 0) {
		double x0[3], x1[3];
		geo2cart(0.0, 0.5 * (lon0 + lon1), 0.5 * (lat0 + lat1), x0);
		geo2cart(0.0, atm->lon[atm->np], atm->lat[atm->np], x1);
		const double rad =
		  RE * acos(DOTP(x0, x1) / sqrt(DOTP(x0, x0)) /
			    sqrt(DOTP(x1, x1)));
		if (rad > bellrad)
		  continue;
		if (ctl->qnt_m >= 0)
		  atm->q[ctl->qnt_m][atm->np] =
		    0.5 * (1. + cos(M_PI * rad / bellrad));
		if (ctl->qnt_vmr >= 0)
		  atm->q[ctl->qnt_vmr][atm->np] =
		    0.5 * (1. + cos(M_PI * rad / bellrad));
	      }

	      /* Apply column-mass and globally well-mixed air-mass weighting... */
	      if (col_mass) {
		INTPOL_INIT;
		double ps;
		intpol_met_time_2d(met0, met0->ps, met1, met1->ps,
				   atm->time[atm->np], atm->lon[atm->np],
				   atm->lat[atm->np], &ps, ci, cw, 1);
		const double dpcol = ps - ptop;
		if (gsl_rng_uniform(rng) > dpcol / dpcolmax)
		  continue;
		if (well_mixed)
		  atm->p[atm->np] = ptop + dpcol * gsl_rng_uniform(rng);
	      }

	      /* Set particle counter... */
	      ++atm->np;
	    }

  } while (init_np > 0 && atm->np < init_np);

  /* Check number of air parcels... */
  if (atm->np <= 0)
    ERRMSG("Did not create any air parcels!");

  /* Initialize mass... */
  if (ctl->qnt_m >= 0 && bellrad <= 0)
    for (int ip = 0; ip < atm->np; ip++)
      atm->q[ctl->qnt_m][ip] = m / atm->np;

  /* Initialize volume mixing ratio... */
  if (ctl->qnt_vmr >= 0 && bellrad <= 0)
    for (int ip = 0; ip < atm->np; ip++)
      atm->q[ctl->qnt_vmr][ip] = vmr;

  /* Initialize air parcel index... */
  if (ctl->qnt_idx >= 0)
    for (int ip = 0; ip < atm->np; ip++)
      atm->q[ctl->qnt_idx][ip] = idx_offset + ip;

  /* Initialize age of air... */
  if (ctl->qnt_aoa >= 0)
    for (int ip = 0; ip < atm->np; ip++)
      atm->q[ctl->qnt_aoa][ip] = atm->time[ip];

  /* Save data... */
  mptrac_write_atm(argv[2], ctl, atm, 0);

  /* Free... */
  gsl_rng_free(rng);
  mptrac_free(ctl, cache, clim, met0, met1, atm, depo, dd);

  return EXIT_SUCCESS;
}

/*****************************************************************************/

/*! Print command-line help. */
void usage(
  void) {

  printf("\nMPTRAC atm_init tool.\n\n");
  printf
    ("Create an atmospheric data file with initial air parcel positions.\n");
  printf("\n");
  printf("Usage:\n");
  printf("  atm_init <ctl> <atm_out> [KEY VALUE ...]\n");
  printf("\n");
  printf("Arguments:\n");
  printf("  <ctl>      Control file.\n");
  printf("  <atm_out>  Atmospheric output file.\n");
  printf("  [KEY VALUE]  Optional control parameters.\n");
  printf("\nFurther information:\n");
  printf("  Manual: https://slcs-jsc.github.io/mptrac/\n");
}
