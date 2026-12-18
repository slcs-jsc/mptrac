#! /bin/bash

# Check GRIB meteorology maps and zonal means against references.

# Use the local build and fixed runtime settings for reproducible results.
export LD_LIBRARY_PATH=../../libs/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export OMP_NUM_THREADS=4
export LANG=C
export LC_ALL=C

trac=../../src

# Clear prior output before comparing with the references.
rm -rf data && mkdir -p data

# Write zonal mean data...
$trac/met_zm - ./data/testzm.tab \
	     ./gribdata/gb_2011060600_small_XX.grb \
	     MET_TYPE 6 MET_PRESS_LEVEL_DEF 6 

# Write map data...
$trac/met_map - ./data/testmap.tab \
	      ./gribdata/gb_2011060600_small_XX.grb \
	      MET_TYPE 6 MET_PRESS_LEVEL_DEF 6 \
	      MAP_LON0 5.1 MAP_LON1 15

# Compare files...
echo -e "\nCompare results..."
error=0
shopt -s nullglob
references=(data.ref/*.tab)
if (( ${#references[@]} == 0 )); then
    echo "No reference tables in data.ref" >&2
    exit 1
fi
for f in "${references[@]}" ; do
    diff -q -s data/"$(basename "$f")" "$f" || error=1
done
exit $error
