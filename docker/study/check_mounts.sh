#!/bin/sh
# Check the two study mounts before `docker run`, and print the resolved data directory.
# The work directory is the current directory (make runs recipes in the checkout);
# the data directory is $DALY_DATA_DIR. Exits non-zero with a message on refusal.
set -eu

fail() { echo "study-guard: refusing to mount: $*" >&2; exit 2; }

nl='
'
check_chars() {  # docker --mount takes comma-separated fields, so these characters break it
  case $2 in
    *,*|*\"*|*\'*|*"$nl"*) fail "$1 '$2' contains a comma, a quote or a newline" ;;
  esac
}

work=$(pwd -P)
check_chars "work directory" "$work"
[ ! -e "$work/.env" ] || fail "the work directory $work contains a .env file"

raw=${DALY_DATA_DIR-}
[ -n "$raw" ] || fail "DALY_DATA_DIR is empty"
check_chars "DALY_DATA_DIR" "$raw"
[ -d "$raw" ] || fail "DALY_DATA_DIR '$raw' is not a directory"
data=$(cd "$raw" && pwd -P)
check_chars "DALY_DATA_DIR (resolved)" "$data"
[ "$data" != / ] || fail "DALY_DATA_DIR resolves to the filesystem root"

# Accept only a landing directory: .../data/landing, or a directory that directly
# holds at least one known source subdirectory.
layout=no
if [ "$(basename "$data")" = landing ] && [ "$(basename "$(dirname "$data")")" = data ]; then
  layout=yes
fi
for source in "$data"/cams_eac4_reanalysis "$data"/copernicus_era5_land "$data"/ghsl \
              "$data"/openaq_measurements "$data"/london_*; do
  [ -d "$source" ] && layout=yes
done
[ "$layout" = yes ] || fail "'$data' is neither a data/landing directory nor holds a known source subdirectory"

found=$(find "$data" -mindepth 1 -maxdepth 2 \( -name .env -o -name '.env.*' -o -name .ssh -o -name .git \) -print 2>/dev/null | head -n 1)
[ -z "$found" ] || fail "'$data' has $found within two levels"

printf '%s\n' "$data"
