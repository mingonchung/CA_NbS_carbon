#!/bin/bash
# CA carbon revision pipeline
# Download the Wildland Almanac California v2026.1 layers this pipeline needs.
#
# The stage 3 scripts do NOT download anything. They read from disk only.
# Run this before the first probe, and again after a scratch purge.
#
# With no argument, downloads all 245 files into the folder layout the
# registries expect. Only the six layers used by 3a and 3b are pulled, not all
# 18 properties. From Fire_LCP only the CH band and the three static
# topographic bands are taken, not all eight bands.
#
# With layer names as arguments, downloads those layers only. Used for partial
# rebuilds after a scratch purge, where one stage needs one layer. Example: the
# November 2026 stage 6 rebuild needs Disturbance_TreeFrac alone (5b reads
# Disturbance_AGB only where present, and 6a never reads it).
#
# Raw rasters live on scratch only. The full set exceeds the /projects quota,
# so a purge means a re-download, not a restore.
#
# Filenames follow WildlandAlmanac_CA_{Property}_{WaterYear}.tif, so the file
# list is deterministic and no listing call is needed.
#
# Where to run. Network and disk bound, not CPU bound. Use a compile node
# (`acompile`), an interactive session, or a short job. Not a login node and not
# an array task. Existing complete files are skipped, so the script is safe to
# rerun after an interruption.
#
# Usage
#   bash download_almanac.sh                                   all six layers
#   bash download_almanac.sh Disturbance_TreeFrac              one layer
#   bash download_almanac.sh Carbon_AGB Carbon_GPP Fire_LCP    several layers

set -u

ROOT="/scratch/alpine/mich9173/CA_carbon/input/almanac"
BASE="https://data.source.coop/wildland-almanac/california/v2026.1"

ALL="Carbon_AGB Carbon_GPP Veg_TreeFrac Disturbance_TreeFrac Disturbance_AGB Fire_LCP"
declare -A EXPECTED=([Carbon_AGB]=41 [Carbon_GPP]=41 [Veg_TreeFrac]=41
                     [Disturbance_TreeFrac]=39 [Disturbance_AGB]=39 [Fire_LCP]=44)

LAYERS="${*:-$ALL}"
for L in $LAYERS; do
  case " $ALL " in
    *" $L "*) ;;
    *) echo "Unknown layer: $L. Choose from: $ALL"; exit 1 ;;
  esac
done

want () { case " $LAYERS " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }

for L in $LAYERS; do mkdir -p "$ROOT/$L"; done

# Scaffold folders for a future release that carries these. Empty for now.
mkdir -p "$ROOT"/{Carbon_NPP,Carbon_NEP,Carbon_NBP}

FAILS=0
fetch () {
  local url="$1" out="$2"
  if [ -s "$out" ]; then
    echo "skip  $(basename "$out")"
    return 0
  fi
  # -C - resumes a partial file, --fail turns an HTTP error into a nonzero exit
  if curl -sS --fail --retry 5 --retry-delay 5 -C - -o "$out" "$url"; then
    echo "ok    $(basename "$out")"
  else
    echo "FAIL  $(basename "$out")"
    FAILS=$((FAILS + 1))
  fi
}

annual () {
  local L="$1" Y0="$2" Y1="$3"
  want "$L" || return 0
  echo "=== $L, $Y0-$Y1 ==="
  for YEAR in $(seq "$Y0" "$Y1"); do
    FILE="WildlandAlmanac_CA_${L}_${YEAR}.tif"
    fetch "${BASE}/${L}/${FILE}" "${ROOT}/${L}/${FILE}"
  done
}

annual Carbon_AGB   1985 2025
annual Carbon_GPP   1985 2025
annual Veg_TreeFrac 1985 2025

# Boundary years 1985 and 2025 are not produced. Each annual estimate needs a
# bracketing pre and post year, which is unavailable at the ends of the series.
annual Disturbance_TreeFrac 1986 2024
annual Disturbance_AGB      1986 2024

if want Fire_LCP; then
  # Canopy height only. Stage 3a reads this band alone, matched by the file
  # pattern in ca_almanac_layers. Units are decimetres, scaled to metres at
  # extraction. Nodata is 0 here, not -9999.
  echo "=== Fire_LCP canopy height, 1985-2025 ==="
  for YEAR in $(seq 1985 2025); do
    FILE="WildlandAlmanac_CA_Fire_LCP_CH_${YEAR}.tif"
    fetch "${BASE}/Fire_LCP/${FILE}" "${ROOT}/Fire_LCP/${FILE}"
  done

  # No year in the filename. Candidates to replace the separately derived
  # elevation, slope, and aspect covariates at stage 3d.
  echo "=== Fire_LCP static topography ==="
  for BAND in Elevation Slope Aspect; do
    FILE="WildlandAlmanac_CA_Fire_LCP_${BAND}.tif"
    fetch "${BASE}/Fire_LCP/${FILE}" "${ROOT}/Fire_LCP/${FILE}"
  done
fi

echo
echo "=== Summary ==="
SHORT=0
for L in $LAYERS; do
  N=$(ls -1 "${ROOT}/${L}"/*.tif 2>/dev/null | wc -l)
  SZ=$(du -sh "${ROOT}/${L}" 2>/dev/null | cut -f1)
  FLAG=""; [ "$N" -lt "${EXPECTED[$L]}" ] && { FLAG="  SHORT"; SHORT=1; }
  printf "%-22s %4s of %3s files  %8s%s\n" "$L" "$N" "${EXPECTED[$L]}" "$SZ" "$FLAG"
done
echo "Failed downloads: $FAILS"

if [ "$FAILS" -gt 0 ] || [ "$SHORT" -gt 0 ]; then
  echo "Incomplete. Rerun with the same arguments, completed files are skipped."
  exit 1
fi
