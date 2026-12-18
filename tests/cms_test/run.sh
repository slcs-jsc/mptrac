#! /bin/bash

# Check Cmultiscale meteorology conversion and mapped output.

# Use the local build and fixed runtime settings for reproducible results.
export LD_LIBRARY_PATH=${LD_LIBRARY_PATH:+$LD_LIBRARY_PATH:}../../libs/build/lib:../../../cmultiscale/cmultiscale/builddir/
export OMP_NUM_THREADS=4

trac=../../src

# Clear prior output before comparing with the references.
rm -rf data && mkdir -p data

# Downsampling and conversion from netCDF to cmultiscale...
$trac/met_conv - ../data/ei_2011_06_05_00.nc 0 data/ei_2011_06_05_00.cms 5 MET_DP 15

# Extract map data...
$trac/met_map - data/map.tab data/ei_2011_06_05_00.cms MET_TYPE 5 MAP_DLON 3 MAP_DLAT 2

# Compare files...
echo -e "\nCompare results..."
error=0
diff -q -s data/map.tab data.ref/map.tab || error=1
if [ ! -s data.ref/sha256sums ]; then
    echo "Missing or empty checksum manifest: data.ref/sha256sums" >&2
    exit 1
fi
while read -r expected file ; do
    actual=$(sha256sum "data/$file" | awk '{print $1}')
    if [ "$actual" = "$expected" ] ; then
        echo "Checksum matches: data/$file"
    else
        echo "Checksum mismatch: data/$file"
        echo "  expected: $expected"
        echo "  actual:   $actual"
        error=1
    fi
done < data.ref/sha256sums
exit $error
