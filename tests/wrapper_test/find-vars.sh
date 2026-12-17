#!/bin/bash
set -euo pipefail

# Check that the C structures and Fortran bind(c) types used by the wrapper
# have the same member names and order, that all 15 shared compile-time
# dimensions have the same values, and that cache_t has the same binary layout.
# Run from tests/wrapper_test with a C compiler, a Fortran compiler, and AWK;
# DEFINES and FPPFLAGS may supply the build's preprocessing options. Generated
# source files, objects, executables, and comparison reports stay in data/.
# Any missing declaration, mismatch, or failed compiler command stops the test.

cc=${CC:-gcc}
fc=${FC:-gfortran}
defines=${DEFINES:-}
fppflags=${FPPFLAGS:--cpp -E -P}
mkdir -p data

# Preprocess the Fortran module with the same dimension overrides as C.
fortran_src=data/mptrac_fortran.pp.f90
$fc $fppflags $defines ../../src/mptrac_fortran.f90 > "$fortran_src"

compare_structure() {
    local name=$1
    local c_body="data/test_${name}_c.asc"
    local f_body="data/test_${name}_f.asc"
    local c_members="data/var_${name}_c.asc"
    local f_members="data/var_${name}_f.asc"

    # Locate a complete C typedef by its declaration and closing type name.
    # For dd_t, compare only the common prefix before the DD-only fields.
    awk -v name="$name" '
        /^[[:space:]]*typedef[[:space:]]+struct[[:space:]]*\{/ {
            inside=1; count=0; prefix=1; next
        }
        inside && $0 ~ "^[[:space:]]*}[[:space:]]*" name "[[:space:]]*;" {
            found=1
            for (i=1; i<=count; i++) print body[i]
            exit
        }
        inside && /^[[:space:]]*}[[:space:]]*[[:alnum:]_]+[[:space:]]*;/ {
            inside=0; next
        }
        inside && name == "dd_t" && /^[[:space:]]*#ifdef[[:space:]]+DD([[:space:]]|$)/ {
            prefix=0
        }
        inside && prefix {body[++count]=$0}
        END {if (!found) {print "Missing C structure: " name > "/dev/stderr"; exit 1}}
    ' ../../src/mptrac.h > "$c_body"

    # Extract the matching Fortran bind(c) declaration after preprocessing.
    awk -v name="$name" '
        $0 ~ "^[[:space:]]*TYPE,[[:space:]]*bind\(c\)[[:space:]]*::[[:space:]]*" name "[[:space:]]*$" {
            inside=1; found=1; next
        }
        inside && $0 ~ "^[[:space:]]*END TYPE[[:space:]]+" name "[[:space:]]*$" {
            closed=1; exit
        }
        inside {print}
        END {if (!found || !closed) {print "Missing or incomplete Fortran structure: " name > "/dev/stderr"; exit 1}}
    ' "$fortran_src" > "$f_body"

    # Compare member identifiers in declaration order. This does not check
    # types, dimensions, or padding; cache_t gets a separate layout check.
    awk '
        {line=$0
         while (1) {
             if (comment) {
                 end=index(line,"*/")
                 if (!end) next
                 line=substr(line,end+2); comment=0
             }
             start=index(line,"/*")
             if (!start) break
             end=index(substr(line,start+2),"*/")
             if (!end) {line=substr(line,1,start-1); comment=1; break}
             line=substr(line,1,start-1) substr(line,start+end+3)
         }
         if (line !~ /;/) next
         sub(/;.*/, "", line)
         sub(/\[.*/, "", line)
         n=split(line, words, /[[:space:]]+/)
         if (words[n] != "") print words[n]
        }
    ' "$c_body" > "$c_members"
    awk '/::/ {print $NF}' "$f_body" > "$f_members"

    if [[ ! -s $c_members ]]; then
        echo "Empty C structure definition: $name" >&2
        return 1
    fi
    if [[ ! -s $f_members ]]; then
        echo "Empty Fortran structure definition: $name" >&2
        return 1
    fi
    if ! cmp -s "$c_members" "$f_members"; then
        echo "C/Fortran member names or order differ in $name:" >&2
        diff -u "$c_members" "$f_members" >&2 || true
        return 1
    fi
    echo "C/Fortran $name members match ($(wc -l < "$c_members"))"
}

# Check every mirrored type, including deposited inventories.
for name in ctl_t met_t clim_t clim_zm_t clim_ts_t clim_photo_t atm_t cache_t depo_t dd_t; do
    compare_structure "$name"
done

# Compile both sides to evaluate macro expressions numerically, including
# the derived global DD dimensions. Each output row names its dimension.
cat > data/dimensions.c <<'EOF'
#include "mptrac.h"
#include <stdio.h>
int main(void) {
EOF
cat > data/dimensions.f90 <<'EOF'
program dimensions
  use mptrac_struct
  implicit none
EOF
while read -r macro parameter; do
    printf '  printf("%%s %%lld\\n", "%s", (long long) (%s));\n' "$macro" "$macro" >> data/dimensions.c
    printf "  print '(a,1x,i0)', '%s', %s\n" "$macro" "$parameter" >> data/dimensions.f90
done <<'EOF'
EX ex
EY ey
EP ep
METVAR metvar
NP npp
NQ nqq
LEN length
CY cyy
CO3 co3
CP cp
CSZA csza
CT ct
CTS cts
DD_EX_GLOB ex_glob
DD_EY_GLOB ey_glob
EOF
printf '  return 0;\n}\n' >> data/dimensions.c
printf 'end program dimensions\n' >> data/dimensions.f90
$cc $defines -I ../../src data/dimensions.c -o data/dimensions_c
(cd data && $fc -c mptrac_fortran.pp.f90 -o cache_layout_module.o)
(cd data && $fc dimensions.f90 cache_layout_module.o -o dimensions_f)
data/dimensions_c > data/dimensions_c.asc
data/dimensions_f > data/dimensions_f.asc
if ! diff -u data/dimensions_c.asc data/dimensions_f.asc; then
    echo "C/Fortran compile-time dimensions differ" >&2
    exit 1
fi
echo "All 15 C/Fortran compile-time dimensions match"

# Compare the binary layout of cache_t, including field sizes and array shape.
# The name/order checks above remain in place for the other mirrored structures.
cat > data/cache_layout.c <<'EOF'
#include "mptrac.h"
#include <stddef.h>
#include <stdio.h>

size_t cache_offset(const void *base, const void *field) {
  return (size_t) ((const char *) field - (const char *) base);
}

#ifdef CACHE_LAYOUT_MAIN
#define FIELD(name, n1, n2) \
  printf("%zu %zu %zu %zu\n", offsetof(cache_t, name), \
         sizeof(((cache_t *) 0)->name), (size_t) (n1), (size_t) (n2))
int main(void) {
  printf("%zu\n", sizeof(cache_t));
  FIELD(iso_ps, NP, 0);
  FIELD(iso_ts, NP, 0);
  FIELD(iso_n, 0, 0);
  FIELD(iso_init, NP, 0);
  FIELD(uvwp, 3, NP);
  FIELD(rs, 3 * NP + 1, 0);
  FIELD(dt, NP, 0);
  return 0;
}
#endif
EOF

cat > data/cache_layout.f90 <<'EOF'
program cache_layout
  use iso_c_binding
  use mptrac_struct, only: cache_t
  implicit none
  type(cache_t), target, save :: cache
  interface
    function cache_offset(base, field) bind(c) result(offset)
      import :: c_ptr, c_size_t
      type(c_ptr), value :: base, field
      integer(c_size_t) :: offset
    end function
  end interface
  type(c_ptr) :: base

  base = c_loc(cache)
  print '(i0)', c_sizeof(cache)
  print '(4(i0,1x))', cache_offset(base,c_loc(cache%iso_ps(1))), &
       c_sizeof(cache%iso_ps), size(cache%iso_ps), 0
  print '(4(i0,1x))', cache_offset(base,c_loc(cache%iso_ts(1))), &
       c_sizeof(cache%iso_ts), size(cache%iso_ts), 0
  print '(4(i0,1x))', cache_offset(base,c_loc(cache%iso_n)), &
       c_sizeof(cache%iso_n), 0, 0
  print '(4(i0,1x))', cache_offset(base,c_loc(cache%iso_init(1))), &
       c_sizeof(cache%iso_init), size(cache%iso_init), 0
  print '(4(i0,1x))', cache_offset(base,c_loc(cache%uvwp(1,1))), &
       c_sizeof(cache%uvwp), size(cache%uvwp,1), size(cache%uvwp,2)
  print '(4(i0,1x))', cache_offset(base,c_loc(cache%rs(1))), &
       c_sizeof(cache%rs), size(cache%rs), 0
  print '(4(i0,1x))', cache_offset(base,c_loc(cache%dt(1))), &
       c_sizeof(cache%dt), size(cache%dt), 0
end program
EOF

$cc $defines -I ../../src -DCACHE_LAYOUT_MAIN \
    data/cache_layout.c -o data/cache_layout_c
$cc $defines -I ../../src -c \
    data/cache_layout.c -o data/cache_layout.o
(cd data && $fc cache_layout.f90 cache_layout.o \
    cache_layout_module.o -o cache_layout_f)
data/cache_layout_c > data/cache_layout_c.asc
data/cache_layout_f > data/cache_layout_f.asc
if ! diff -w -u data/cache_layout_c.asc data/cache_layout_f.asc; then
    echo "C/Fortran cache_t layout differs" >&2
    exit 1
fi
echo "C/Fortran cache_t sizes, offsets, and array shapes are equal"
