# Check eight particles through five snapshots, including delayed release.
# Column 7 stores p/T (mode 2) or potential temperature (mode 3). The
# temperature in output is sampled after transport, so its relation to the
# stored invariant is checked with a tolerance that includes interpolation.
function abs(x) {return x < 0 ? -x : x}

function finish_snapshot() {
    if (count != 8 || abs(mass - 800) > 0.001) bad = 1
    count = mass = 0
    delete seen
}

FILENAME == ARGV[1] {
    if ($1 !~ /^#/ && NF) {
        release[$5] = $1
        initial_mass[$5] = $6
        initial_lon[$5] = $3
        initial_lat[$5] = $4
        initial_count++
    }
    next
}

FILENAME != file {
    if (file != "" && file != ARGV[1]) finish_snapshot()
    file = FILENAME
    snapshots++
}

$1 !~ /^#/ && NF {
    id = $5
    if (!(id in release) || seen[id]++ || abs($6 - initial_mass[id]) > 0.001)
        bad = 1
    count++
    mass += $6
    if (abs($3 - initial_lon[id]) > 0.001 || abs($4 - initial_lat[id]) > 0.001)
        moved = 1
    if (release[id] == start || $1 > delayed) {
        if ($7 <= 0) bad = 1
        if (id in invariant && abs($7 - invariant[id]) > 0.00002 * invariant[id]) bad = 1
        invariant[id] = $7
        p = 1013.25 * exp(-$2 / 7)
        calculated = mode == 2 ? p / $8 : $8 * exp(0.286 * log(1000 / p))
        if (abs(calculated - $7) > 0.001 * $7) bad = 1
    } else if ($7 != 0) bad = 1
}

END {
    finish_snapshot()
    if (initial_count != 8 || snapshots != 5 || !moved) bad = 1
    for (id in release) if (!(id in invariant)) bad = 1
    if (bad) {
        print "Isosurface/sorting invariant check failed for mode", mode > "/dev/stderr"
        exit 1
    }
}
