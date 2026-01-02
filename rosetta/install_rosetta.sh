#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  cat <<'EOF' >&2
Usage: install_rosetta.sh /path/to/Rosetta.tar.(bz2|gz) [release-name]

Provide the path to the official Rosetta source/binary archive downloaded
from https://www.rosettacommons.org/downloads after accepting the license.
Optionally supply a short release-name (e.g. 3.14) to rename the extracted
directory inside rosetta/releases.
EOF
  exit 1
fi

ARCHIVE_INPUT=$1
CUSTOM_NAME=${2:-}

if [[ ! -f "$ARCHIVE_INPUT" ]]; then
  echo "Archive not found: $ARCHIVE_INPUT" >&2
  exit 1
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
RELEASES_DIR="${SCRIPT_DIR}/releases"
DIST_DIR="${SCRIPT_DIR}/dist"
mkdir -p "$RELEASES_DIR" "$DIST_DIR"

ARCHIVE_ABS=$(python3 - <<'PY' "$ARCHIVE_INPUT")
import os
import sys
print(os.path.abspath(sys.argv[1]))
PY
)

ARCHIVE_NAME=$(basename "$ARCHIVE_ABS")
echo "Using Rosetta archive: $ARCHIVE_ABS"

TOP_ENTRY=$(tar -tf "$ARCHIVE_ABS" 2>/dev/null | head -n 1 | cut -d/ -f1)
if [[ -z "$TOP_ENTRY" ]]; then
  echo "Failed to determine the top-level directory in the archive. Is it a valid Rosetta download?" >&2
  exit 1
fi

TARGET_DIR="$RELEASES_DIR/$TOP_ENTRY"

if [[ -e "$TARGET_DIR" ]]; then
  echo "Cleaning up an existing partial extraction for $TARGET_DIR"
  rm -rf "$TARGET_DIR"
fi

echo "Extracting Rosetta into $RELEASES_DIR ..."
tar -xf "$ARCHIVE_ABS" -C "$RELEASES_DIR"

if [[ ! -d "$TARGET_DIR" ]]; then
  echo "Extraction did not produce the expected directory: $TARGET_DIR" >&2
  exit 1
fi

FINAL_DIR="$TARGET_DIR"
if [[ -n "$CUSTOM_NAME" && "$CUSTOM_NAME" != "$TOP_ENTRY" ]]; then
  FINAL_DIR="$RELEASES_DIR/$CUSTOM_NAME"
  if [[ -e "$FINAL_DIR" ]]; then
    echo "Refusing to overwrite existing release directory: $FINAL_DIR" >&2
    exit 1
  fi
  mv "$TARGET_DIR" "$FINAL_DIR"
fi

ln -sfn "$FINAL_DIR" "$SCRIPT_DIR/current"

COPIED_ARCHIVE="$DIST_DIR/$ARCHIVE_NAME"
if [[ "$ARCHIVE_ABS" != "$COPIED_ARCHIVE" ]]; then
  echo "Copying original archive into $DIST_DIR for reference ..."
  cp "$ARCHIVE_ABS" "$COPIED_ARCHIVE"
fi

if command -v sysctl >/dev/null 2>&1; then
  CPU_COUNT=$(sysctl -n hw.physicalcpu 2>/dev/null || true)
  if [[ -z "$CPU_COUNT" ]]; then
    CPU_COUNT=$(sysctl -n hw.ncpu 2>/dev/null || true)
  fi
  if [[ -z "$CPU_COUNT" ]]; then
    CPU_COUNT=4
  fi
elif command -v nproc >/dev/null 2>&1; then
  CPU_COUNT=$(nproc)
else
  CPU_COUNT=4
fi

cat <<EOF

Rosetta extracted to: $FINAL_DIR
Archive copy stored at: $COPIED_ARCHIVE
Symlink updated: $SCRIPT_DIR/current -> $FINAL_DIR

Next steps:
  1. Ensure required build dependencies (scons, clang/gcc, python, etc.) are available.
  2. Build Rosetta binaries from the current directory, for example:
        cd "$SCRIPT_DIR/current/main/source"
        ./scons.py -j$CPU_COUNT mode=release bin
     (adjust extras/variants according to your workflow)
EOF
