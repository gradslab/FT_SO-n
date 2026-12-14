#!/usr/bin/env bash
# Fetch the raw NASA Astrobee meshes needed to regenerate gltf/astrobee_* and gltf/iss_jpm with
# convert_astrobee.py. The converted glTF files are already in the repository, so this is optional.
set -euo pipefail
cd "$(dirname "$0")"
COMMIT=1cb0620121099cc848f5a3db480464188dc91ea3     # nasa/astrobee_media, master as of 2023-03-20
tmp=$(mktemp -d)
git clone -q https://github.com/nasa/astrobee_media.git "$tmp/astrobee_media"
git -C "$tmp/astrobee_media" checkout -q "$COMMIT"
mkdir -p third_party
rm -rf third_party/astrobee_freeflyer third_party/astrobee_iss
cp -R "$tmp/astrobee_media/astrobee_freeflyer" "$tmp/astrobee_media/astrobee_iss" third_party/
rm -rf "$tmp"
echo "fetched astrobee_freeflyer and astrobee_iss into assets/third_party"
