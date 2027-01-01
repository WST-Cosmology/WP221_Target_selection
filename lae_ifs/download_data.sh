#!/bin/bash
# Download the public MUSE HUDF DR2 data (Bacon et al. 2023) used here: about 3.1 GB.
# Destination: $MUSE_UDF_DATA if it is set, otherwise lae_ifs/data (ignored by git).
set -e
here="$(cd "$(dirname "$0")" && pwd)"
dest="${MUSE_UDF_DATA:-$here/data}"
url=https://amused.univ-lyon1.fr/data/UDF/HUDF/download
mkdir -p "$dest/cube" "$dest/catalog"
cd "$dest/catalog"
[ -f dr2_main_09.fits ] || { curl -fL -O "$url/UDF_HUDF_Catalogs_FULL.tar.gz"; tar xzf UDF_HUDF_Catalogs_FULL.tar.gz; }
cd "$dest/cube"
# 3062799360 bytes expected ; an interrupted download is resumed
[ "$(wc -c < DATACUBE_UDF-10.fits 2>/dev/null | tr -d ' ')" = 3062799360 ] || curl -fL -C - -O "$url/DATACUBE_UDF-10.fits"
echo "Data ready in $dest"
