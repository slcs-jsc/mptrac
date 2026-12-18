#! /bin/bash
set -o pipefail

# Check meteorology compression round trips, metadata, and checksums.

# Use the local build and fixed runtime settings for reproducible results.
export LD_LIBRARY_PATH=../../libs/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export OMP_NUM_THREADS=4
if [ -d ../../libs/build/share/netcdf-plugins ]; then
    export HDF5_PLUGIN_PATH=../../libs/build/share/netcdf-plugins${HDF5_PLUGIN_PATH:+:$HDF5_PLUGIN_PATH}
fi

trac=../../src
error=0
skipped_outputs=()

# Skip a codec only when its requested support is absent from the build...
convert_optional() {
    local name=$1 type=$2 unavailable=$3
    shift 3
    local compressed="data/ei_2011_06_05_00.$name"
    local output="data/${name}2bin_2011_06_05_00.bin"
    local logfile="data/ei_2011_06_05_00.$name.log"
    local status

    if $trac/met_conv - data/ei_2011_06_05_00.bin 1 "$compressed" "$type" \
	   MET_COMP_LOGFILE "$logfile" "$@" > "$logfile.output" 2>&1 ; then
	cat "$logfile.output"
	if ! $trac/met_conv - "$compressed" "$type" "$output" 1 "$@" ; then
	    error=1
	fi
    else
	status=$?
	if [ "$status" -eq 1 ] && grep -Fq "$unavailable" "$logfile.output" ; then
	    echo "Skipping unavailable compression codec: $name"
	    skipped_outputs+=("$output")
	    rm -f "$compressed"
	else
	    cat "$logfile.output"
	    error=1
	fi
    fi
}

# Clear prior output before comparing with the references.
rm -rf data && mkdir -p data

# Downsampling and conversion from netCDF to binary...
$trac/met_conv - ../data/ei_2011_06_05_00.nc 0 data/ei_2011_06_05_00.bin 1 \
	       MET_DX 6 MET_DY 3 MET_DP 2 MET_SX 6 MET_SY 3 MET_SP 2

# Convert from binary to compressed data...
$trac/met_conv - data/ei_2011_06_05_00.bin 1 data/ei_2011_06_05_00.nc 0 \
	       MET_NC_LEVEL 0

# Test netCDF lossless filters and Granular BitRound independently and together...
for setting in 'zlib 3 0' 'zstd -3 0' 'quant 0 4' \
	       'zlib_quant 3 4' 'zstd_quant -3 4' 'mixed 0 4' ; do
    read -r name level quant <<< "$setting"
    quant_args=()
    if [ "$name" = mixed ]; then
	quant_args+=('MET_NC_QUANT[1]' 3 'MET_NC_QUANT[2]' 0
	             'MET_NC_QUANT[6]' 5)
    fi
    quant_args+=('MET_NC_QUANT[*]' "$quant")
    ncfile="data/ei_${name}_2011_06_05_00.nc"
    binfile="data/nc_${name}2bin_2011_06_05_00.bin"
    logfile="data/nc_${name}.log"
    if $trac/met_conv - data/ei_2011_06_05_00.bin 1 "$ncfile" 0 \
	    MET_NC_LEVEL "$level" "${quant_args[@]}" > "$logfile" 2>&1 ; then
	if ! $trac/met_conv - "$ncfile" 0 "$binfile" 1 > "data/nc_${name}2bin.log" 2>&1 ; then
	    cat "data/nc_${name}2bin.log"
	    error=1
	fi
    else
	status=$?
	if [ "$status" -eq 1 ] && \
	    grep -Fq 'requires MPTRAC compiled with NC4_FILTERS=1' "$logfile" ; then
	    echo "Skipping unavailable netCDF feature: $name"
	    skipped_outputs+=("$binfile")
	    rm -f "$ncfile"
	elif [ "$status" -eq 1 ] && [ "$level" -lt 0 ] && \
	    grep -Fq 'NetCDF Zstandard compression is unavailable in this netCDF library' "$logfile" ; then
	    echo "Skipping unavailable netCDF Zstandard compression: $name"
	    skipped_outputs+=("$binfile")
	    rm -f "$ncfile"
	else
	    cat "$logfile"
	    error=1
	fi
    fi
done
$trac/met_conv - data/ei_2011_06_05_00.bin 1 data/ei_2011_06_05_00.pck 2 \
	       MET_COMP_LOGFILE data/ei_2011_06_05_00.pck.log
convert_optional pckzstd 2 'MPTRAC was compiled without ZSTD compression!' MET_PCK_ZSTD 1
convert_optional zfp 3 'MPTRAC was compiled without ZFP compression!'
convert_optional zstd 4 'MPTRAC was compiled without ZSTD compression!'
convert_optional sz3 7 'MPTRAC was compiled without SZ3 compression!'
convert_optional zfp_scaled 3 'MPTRAC was compiled without ZFP compression!' MET_LOSSY_SCALE 1
convert_optional sz3_scaled 7 'MPTRAC was compiled without SZ3 compression!' MET_LOSSY_SCALE 1
convert_optional lz4 8 'MPTRAC was compiled without LZ4 compression!'

# Convert from compressed to binary data...
$trac/met_conv - data/ei_2011_06_05_00.nc 0 data/nc2bin_2011_06_05_00.bin 1
$trac/met_conv - data/ei_2011_06_05_00.pck 2 data/pck2bin_2011_06_05_00.bin 1

# Inspect netCDF metadata when ncdump is available...
if [ -x ../../libs/build/bin/ncdump ]; then
    ncdump=../../libs/build/bin/ncdump
else
    ncdump=$(command -v ncdump)
fi
if [ -n "$ncdump" ]; then
    coord_vars=time,lon,lat,lev
    surface_vars=sp,z,t2m,u10m,v10m,iews,inss,ishf,lsm,sstk,blp,pt,tt,zt,h2ot,pct,pcb,cl,plcl,plfc,pel,cape,cin,o3c
    for setting in 'plain 0 0' 'zlib 3 0' 'zstd -3 0' 'quant 0 4' \
	           'zlib_quant 3 4' 'zstd_quant -3 4' 'mixed 0 4' ; do
	read -r name level quant <<< "$setting"
	if [ "$name" = plain ]; then
	    ncfile=data/ei_2011_06_05_00.nc
	else
	    ncfile="data/ei_${name}_2011_06_05_00.nc"
	fi
	[ -s "$ncfile" ] || continue
	header="data/nc_${name}.header"
	if ! "$ncdump" -hs "$ncfile" > "$header" ; then
	    echo "Cannot inspect netCDF metadata: $ncfile"
	    error=1
	    continue
	fi
	metadata_error=0
	case "$level" in
	    0) if grep -Eq '^[[:space:]]*t:(_DeflateLevel|_Filter)' "$header" ; then metadata_error=1; fi ;;
	    3) grep -q 't:_DeflateLevel = 3' "$header" && \
	       grep -q 't:_Shuffle = "true"' "$header" || metadata_error=1 ;;
	   -3) grep -q 't:_Filter = "32015,3"' "$header" || metadata_error=1 ;;
	esac
	if [ "$name" = mixed ]; then
	    grep -q 't:_QuantizeGranularBitRoundNumberOfSignificantDigits = 3' "$header" && \
	    grep -q 'q:_QuantizeGranularBitRoundNumberOfSignificantDigits = 5' "$header" && \
	    grep -q 'v:_QuantizeGranularBitRoundNumberOfSignificantDigits = 4' "$header" || metadata_error=1
	    if grep -q 'u:_QuantizeGranularBitRoundNumberOfSignificantDigits' "$header" ; then
		metadata_error=1
	    fi
	elif [ "$quant" = 4 ]; then
	    grep -q 't:_QuantizeGranularBitRoundNumberOfSignificantDigits = 4' "$header" || metadata_error=1
	elif grep -q 't:_QuantizeGranularBitRoundNumberOfSignificantDigits' "$header" ; then
	    metadata_error=1
	fi
	for var in ${surface_vars//,/ } ; do
	    if grep -q "$var:_QuantizeGranularBitRoundNumberOfSignificantDigits" "$header" ; then
		metadata_error=1
	    fi
	    case "$level" in
		0) if grep -Eq "^[[:space:]]*$var:(_DeflateLevel|_Filter)" "$header" ; then metadata_error=1; fi ;;
		3) grep -q "$var:_DeflateLevel = 3" "$header" && \
		   grep -q "$var:_Shuffle = \"true\"" "$header" || metadata_error=1 ;;
	       -3) grep -q "$var:_Filter = \"32015,3\"" "$header" || metadata_error=1 ;;
	    esac
	done
	for var in ${coord_vars//,/ } ; do
	    if grep -q "$var:_QuantizeGranularBitRoundNumberOfSignificantDigits" "$header" ; then
		metadata_error=1
	    fi
	done
	if [ "$metadata_error" -ne 0 ]; then
	    echo "Unexpected netCDF metadata: $ncfile"
	    error=1
	fi
	if ! "$ncdump" -v "$surface_vars" -p 9,17 "$ncfile" | sed -n '/^data:/,$p' > "data/nc_${name}.surface" ||
	   [ ! -s "data/nc_${name}.surface" ]; then
	    echo "Failed to extract netCDF surface data: $ncfile"
	    error=1
	fi
	if ! "$ncdump" -v "$coord_vars" -p 9,17 "$ncfile" | sed -n '/^data:/,$p' > "data/nc_${name}.coords" ||
	   [ ! -s "data/nc_${name}.coords" ]; then
	    echo "Failed to extract netCDF coordinates: $ncfile"
	    error=1
	fi
	if [ "$name" != plain ] && ! cmp -s data/nc_plain.surface "data/nc_${name}.surface" ; then
	    echo "2-D netCDF values differ from unquantized output: $ncfile"
	    error=1
	fi
	if [ "$name" != plain ] && ! cmp -s data/nc_plain.coords "data/nc_${name}.coords" ; then
	    echo "NetCDF coordinates differ from unquantized output: $ncfile"
	    error=1
	fi
    done
    if ! grep -q 'NaNf' data/nc_plain.surface ; then
	echo "No 2-D NaNs in netCDF compression test fixture!"
	error=1
    fi
    if [ -s data/ei_mixed_2011_06_05_00.nc ]; then
	for var in t u ; do
	    if ! "$ncdump" -v "$var" -p 9,17 data/ei_2011_06_05_00.nc | sed -n '/^data:/,$p' > "data/nc_plain_${var}.data" ||
	       [ ! -s "data/nc_plain_${var}.data" ]; then
		echo "Failed to extract plain netCDF $var data"
		error=1
	    fi
	    if ! "$ncdump" -v "$var" -p 9,17 data/ei_mixed_2011_06_05_00.nc | sed -n '/^data:/,$p' > "data/nc_mixed_${var}.data" ||
	       [ ! -s "data/nc_mixed_${var}.data" ]; then
		echo "Failed to extract mixed netCDF $var data"
		error=1
	    fi
	done
	if ! cmp -s data/nc_plain_u.data data/nc_mixed_u.data || \
	   cmp -s data/nc_plain_t.data data/nc_mixed_t.data ; then
	    echo "Unexpected 3-D values in mixed-quantization netCDF output!"
	    error=1
	fi
    fi
fi

# Quantization must change the data independently of the lossless filter...
if [ -s data/nc_quant2bin_2011_06_05_00.bin ] && \
    [ "$(sha256sum data/nc_quant2bin_2011_06_05_00.bin | awk '{print $1}')" = \
      "$(sha256sum data/nc2bin_2011_06_05_00.bin | awk '{print $1}')" ]; then
    echo "Quantized netCDF output matches unquantized output!"
    error=1
fi

# Compare checksums...
echo -e "\nCompare results..."
refdir=data.ref
if [ "$(uname -m)" = aarch64 ]; then
    refdir=data.ref.arm
fi
if [ ! -s "$refdir/sha256sums" ]; then
    echo "Missing or empty checksum manifest: $refdir/sha256sums" >&2
    exit 1
fi
while read -r expected file ; do
    if [ ! -s "data/$file" ] ; then
	if [[ " ${skipped_outputs[*]} " == *" data/$file "* ]] ; then
	    echo "Checksum skipped (optional output unavailable): data/$file"
	else
	    echo "Missing checksum output: data/$file"
	    error=1
	fi
	continue
    fi
    if [ "$expected" = UNVERIFIED_ARM64 ] ; then
	echo "Unverified ARM64 checksum: data/$file"
	error=1
	continue
    fi
    actual=$(sha256sum "data/$file" | awk '{print $1}')
    if [ "$actual" = "$expected" ] ; then
        echo "Checksum matches: data/$file"
    else
        echo "Checksum mismatch: data/$file"
        echo "  expected: $expected"
        echo "  actual:   $actual"
        error=1
    fi
done < "$refdir/sha256sums"
exit $error
