#! /bin/bash

# Check particle initialization, conversion, statistics, and gridding against references.

# Use the local build and fixed runtime settings for reproducible results.
export LD_LIBRARY_PATH=../../libs/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export OMP_NUM_THREADS=4

trac=../../src

# Clear prior output before comparing with the references.
rm -rf data && mkdir -p data

# Create paired particle populations for conversion and statistics checks.
qnt="NQ 3 QNT_NAME[0] aoa QNT_NAME[1] m QNT_NAME[2] vmr"
$trac/atm_init - data/atm_2000_01_01_00_00_00.tab \
	       INIT_Z0 30 INIT_Z1 30 INIT_UZ 60 \
	       INIT_ULON 360 INIT_ULAT 180 \
	       INIT_EVENLY 1 INIT_REP 10000 INIT_MASS 1e9 INIT_VMR 1e-9 $qnt

$trac/atm_init - data/atm2_2000_01_01_00_00_00.tab \
	       INIT_Z0 30 INIT_Z1 30 INIT_UZ 60 \
	       INIT_ULON 360 INIT_ULAT 180 \
	       INIT_EVENLY 1 INIT_REP 10000 INIT_MASS 2e9 INIT_VMR 2e-9 $qnt

$trac/atm_init - data/atm_2000_01_02_00_00_00.tab \
	       INIT_T0 86400 INIT_T1 86400 \
	       INIT_Z0 30 INIT_Z1 30 INIT_UZ 60 \
	       INIT_ULON 360 INIT_ULAT 180 \
	       INIT_EVENLY 1 INIT_REP 10000 INIT_MASS 3e9 INIT_VMR 3e-9 $qnt

export GSL_RNG_SEED=123
$trac/atm_init - data/atm2_2000_01_02_00_00_00.tab \
	       INIT_T0 86400 INIT_T1 86400 \
	       INIT_Z0 30 INIT_Z1 30 INIT_UZ 60 \
	       INIT_ULON 360 INIT_ULAT 180 \
	       INIT_EVENLY 1 INIT_REP 10000 INIT_MASS 4e9 INIT_VMR 4e-9 $qnt

# Check particle round trips through binary and netCDF formats.
$trac/atm_conv - data/atm_2000_01_01_00_00_00.tab 0 data/atm.bin 1 $qnt
$trac/atm_conv - data/atm.bin 1 data/atm_ascii_from_bin.tab 0 $qnt
diff -s data/atm_ascii_from_bin.tab data/atm_2000_01_01_00_00_00.tab || exit 1

$trac/atm_conv - data/atm_2000_01_01_00_00_00.tab 0 data/atm.nc 2 $qnt
$trac/atm_conv - data/atm.nc 2 data/atm_ascii_from_nc.tab 0 $qnt
diff -s data/atm_ascii_from_nc.tab data/atm_2000_01_01_00_00_00.tab || exit 1

# Filter particles by index, location, and distance.
$trac/atm_select - data/atm_select.tab data/atm_2000_01_01_00_00_00.tab \
		 SELECT_IP0 1000 SELECT_IP1 9000 SELECT_STRIDE 2 \
		 SELECT_Z0 10 SELECT_Z1 50 \
		 SELECT_LON0 -20 SELECT_LON1 60 \
		 SELECT_LAT0 -30 SELECT_LAT1 50 \
		 SELECT_RLON 20 SELECT_RLAT 10 \
		 SELECT_R0 2000 SELECT_R1 5000 $qnt

# Check spatial statistics for the initial population.
for param in mean stddev min max skew kurt median absdev mad ; do
    $trac/atm_stat - data/stat_$param.tab $param \
		   data/atm_2000_01_01_00_00_00.tab \
		   STAT_Z0 5 STAT_Z1 55 \
		   STAT_LAT0 -75 STAT_LAT1 75 \
		   STAT_LON0 -150 STAT_LON1 150 $qnt
done

# Compare paired populations at two times.
# Omit stddev, skew, and kurt because their results vary between compilers.
for param in mean min max median absdev mad ; do
    extra=""
    if [ "$param" = mean ] ; then
        extra="DIST_REL_MIN[2] 1e-8"
    fi
    $trac/atm_dist - data/dist_$param.tab $param \
		   data/atm_2000_01_01_00_00_00.tab \
		   data/atm2_2000_01_01_00_00_00.tab \
		   data/atm_2000_01_02_00_00_00.tab \
		   data/atm2_2000_01_02_00_00_00.tab \
		   DIST_Z0 5 DIST_Z1 55 \
		   DIST_LAT0 -75 DIST_LAT1 75 \
		   DIST_LON0 -150 DIST_LON1 150 $extra $qnt
done

# Check both grid output types from the initial particles.
$trac/atm2grid - data/atm_2000_01_01_00_00_00.tab \
	       GRID_BASENAME data/grid GRID_NX 72 GRID_NY 36 $qnt MOLMASS 64.066
$trac/atm2grid - data/atm_2000_01_01_00_00_00.tab \
	       GRID_BASENAME data/grid GRID_NX 72 GRID_NY 36 $qnt MOLMASS 64.066 GRID_TYPE 1

# Compare generated tables with architecture-specific references.
echo -e "\nCompare results..."
refdir=data.ref
if [ "$(uname -m)" = aarch64 ]; then
    refdir=data.ref.arm
fi
error=0
for f in "$refdir"/*.tab ; do
    diff -q -s data/"$(basename "$f")" "$f" || error=1
done

# Reject initialization steps and particle counts that cannot form a valid file.
if $trac/atm_init - data/invalid.tab INIT_DT 0 > data/invalid.log 2>&1; then
    error=1
fi
grep -q 'INIT_DT, INIT_DLON, and INIT_DLAT must be positive and finite' data/invalid.log || error=1
if $trac/atm_init - data/invalid.tab INIT_LON0 1 INIT_LON1 0 > data/invalid.log 2>&1; then
    error=1
fi
grep -q 'INIT time, vertical, longitude, and latitude ranges must be ascending' data/invalid.log || error=1
if $trac/atm_split - data/atm_2000_01_01_00_00_00.tab data/invalid.tab SPLIT_N 0 $qnt > data/invalid.log 2>&1; then
    error=1
fi
grep -q 'SPLIT_N must be an integer between 1 and NP' data/invalid.log || error=1
cp data/atm.bin data/invalid_count.bin
dd if=/dev/zero of=data/invalid_count.bin bs=1 seek=4 count=4 conv=notrunc status=none
if $trac/atm_conv - data/invalid_count.bin 1 data/invalid.tab 0 $qnt > data/invalid.log 2>&1; then
    error=1
fi
grep -q 'Number of particles in binary data is out of range' data/invalid.log || error=1
exit $error
