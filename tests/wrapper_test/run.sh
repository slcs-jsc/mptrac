#!/bin/bash
set -euo pipefail

# Compare serial C and Fortran wrapper output after checking their shared
# structures and dimensions. Run from tests/wrapper_test after building both
# executables, with the test meteorology and local libraries available.
# DD=1 dispatches to run_dd.sh for the MPI comparison.
if [[ ${DD:-0} == 1 ]]; then
    exec ./run_dd.sh
fi

# Set the runtime environment.
ulimit -s unlimited
export LD_LIBRARY_PATH=../../libs/build/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=4
export LANG=C
export LC_ALL=C

trac=../../src

# Prepare separate output directories for C and Fortran.
rm -rf data && mkdir -p data
mkdir -p data/c
mkdir -p data/fortran

# Check mirrored structures and compile-time dimensions.
./find-vars.sh

# Set the simulation time range.
t0=$($trac/time2jsec 2011 6 5 0 0 0 0)
t1=$($trac/time2jsec 2011 6 8 0 0 0 0)

# Create the control parameter file.
cat > data/trac.ctl <<EOF
NQ = 13
QNT_NAME[0] = t
QNT_NAME[1] = u
QNT_NAME[2] = v
QNT_NAME[3] = w
QNT_NAME[4] = zg
QNT_NAME[5] = pv
QNT_NAME[6] = ps
QNT_NAME[7] = pt
QNT_NAME[8] = m
QNT_NAME[9] = stat
QNT_NAME[10] = ens
QNT_NAME[11] = Cccl3f
QNT_NAME[12] = Cx
METBASE = ../data/ei
MET_DT_OUT = 86400.0
SPECIES = SO2
BOUND_LAT0 = -90
BOUND_LAT1 = 90
BOUND_P0 = 1e10
BOUND_P1 = -1e10
BOUND_DPS = 100.0
BOUND_MASS = 0.0
CONV_CAPE = 0.0
H2O2_CHEM_REACTION = 1
TRACER_CHEM = 1
DIFFUSION = 1
TDEC_TROP = 259200.0
TDEC_STRAT = 259200.0
DRY_DEPO_VDEP = 0.15
DRY_DEPO_MODE = 1
DRY_DEPO_DZ = 30
MIXING_TAU_TROP = 3598199.699849905
MIXING_TAU_STRAT = 3599998199.9996996
DT_MET = 86400.0
T_STOP = $t1
CSI_OBSMIN = 1e-5
CSI_MODMIN = 1e-5
GRID_LON0 = -90
GRID_LON1 = 60
GRID_LAT0 = -60
GRID_LAT1 = -15
GRID_NX = 300
GRID_NY = 90
SAMPLE_DZ = 100
STAT_LON = -22
STAT_LAT = -40
INIT_MASS = 1e9
EOF

# Create the observation file.
echo | awk -v tobs="$($trac/time2jsec 2011 6 7 0 0 0 0)" '{
  for(lon=-25; lon<=-15; lon+=0.5)
    for(lat=-50; lat<=-25; lat+=1) {
      if(lon>=-24 && lon<=-21 && lat>=-36 && lat<=-28)
        obs=0.005
      else
        obs=0
      printf("%.2f %g %g %g %g\n", tobs, 0, lon, lat, obs)
    }
}' > data/obs.tab

# Set initial air parcel positions.
$trac/atm_init data/trac.ctl data/atm_init.tab \
	       INIT_T0 "$t0" INIT_T1 "$t0" \
	       INIT_Z0 10.0 INIT_Z1 10.0 \
	       INIT_LON0 -72.117 INIT_LON1 -72.117 \
	       INIT_LAT0 -40.59 INIT_LAT1 -40.59

# Split air parcels.
$trac/atm_split data/trac.ctl data/atm_init.tab data/atm_split.tab \
		SPLIT_N 10000 SPLIT_M 1e9 SPLIT_DX 30.0 SPLIT_DZ 5.0

# Calculate trajectories with the C executable.
echo "C Code..."
echo "data" > data/dirlist
$trac/trac data/dirlist trac.ctl atm_split.tab \
	   ATM_BASENAME atm GRID_BASENAME grid \
	   ENS_BASENAME ens STAT_BASENAME station \
	   CSI_BASENAME csi CSI_OBSFILE data/obs.tab \
	   PROF_BASENAME prof PROF_OBSFILE data/obs.tab \
           SAMPLE_BASENAME sample SAMPLE_OBSFILE data/obs.tab \
	   VTK_BASENAME atm

# Save the C output for comparison.
mv data/*00.tab data/*.vtk data/c/

# Calculate trajectories with the Fortran wrapper.
echo "Fortran Wrapper..."
echo "data" > data/dirlist
$trac/trac_fortran data/dirlist trac.ctl atm_split.tab \
	   ATM_BASENAME atm GRID_BASENAME grid \
	   ENS_BASENAME ens STAT_BASENAME station \
	   CSI_BASENAME csi CSI_OBSFILE data/obs.tab \
	   PROF_BASENAME prof PROF_OBSFILE data/obs.tab \
           SAMPLE_BASENAME sample SAMPLE_OBSFILE data/obs.tab \
	   VTK_BASENAME atm

mv data/*00.tab data/*.vtk data/fortran/

# Compare every generated table and VTK file.
echo -e "\nCompare results..."
shopt -s nullglob
c_outputs=(data/c/*.tab data/c/*.vtk)
fortran_outputs=(data/fortran/*.tab data/fortran/*.vtk)
if (( ${#c_outputs[@]} == 0 || ${#c_outputs[@]} != ${#fortran_outputs[@]} )); then
    echo "Missing or unequal numbers of C and Fortran outputs" >&2
    exit 1
fi
for f in "${c_outputs[@]}"; do
    diff -q -s data/fortran/"$(basename "$f")" "$f"
done
