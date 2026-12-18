#! /bin/bash

# Check time conversion and small physical utility programs.

# Use the local build and fixed runtime settings for reproducible results.
export LD_LIBRARY_PATH=../../libs/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export OMP_NUM_THREADS=4

trac=../../src

# Clear prior output before comparing with the references.
rm -rf data && mkdir -p data

# Check calendar and day-of-year conversions over representative dates.
echo "checking time..."
(for year in 1900 1980 2000 2020 2100 ; do
    for mon in 1 7 12 ; do
	for day in 1 15 31 ; do
	    for hour in 0 12 24 ; do
		t0=$($trac/time2jsec $year $mon $day $hour 0 0 0)
		echo "$($trac/jsec2time "$t0") = $t0"
		d0=$($trac/day2doy $year $mon $day)
		echo "$($trac/doy2day $d0) = $d0"
	    done
	done
    done
done) > data/time.tab

# Check sedimentation across pressure, temperature, size, and density.
echo "checking sedi..."
(for p in 1000 100 10 1 ; do
    for t in 200 250 300 ; do
	for rp in 0.1 1 10 100 ; do
	    for rho in 500 1000 2000 ; do
		echo
		$trac/sedi $p $t $rp $rho
	    done
	done
    done
done) > data/sedi.tab

# Check NAT thresholds across water and nitric-acid concentrations.
echo "checking tnat..."
(for p in 1000 100 10 1 ; do
    for h2o in 2e-6 4e-6 6e-6 ; do
	for hno3 in 1e-9 4e-9 9e-9 ; do
	    echo
	    $trac/tnat $p $h2o $hno3
	done
    done
done) > data/tnat.tab

# Compare generated tables with the checked-in references.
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
