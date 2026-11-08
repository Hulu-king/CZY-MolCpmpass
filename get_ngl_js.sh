#!/usr/bin/env bash
set -euo pipefail
TARGET_DIR="/opt/czy-gromacs-view/czy_viewer_assets"
TARGET_FILE="/opt/czy-gromacs-view/czy_viewer_assets/ngl.js"
mkdir -p "$TARGET_DIR"
URLS=(
  "https://cdn.jsdelivr.net/npm/ngl@2.0.0-dev.39/dist/ngl.js"
  "https://unpkg.com/ngl@2.0.0-dev.39/dist/ngl.js"
)
for url in "${URLS[@]}"; do
  echo "Trying: $url"
  if command -v curl >/dev/null 2>&1; then
    if curl -L --fail "$url" -o "$TARGET_FILE"; then
      echo "Saved to $TARGET_FILE"
      exit 0
    fi
  fi
  if command -v wget >/dev/null 2>&1; then
    if wget -O "$TARGET_FILE" "$url"; then
      echo "Saved to $TARGET_FILE"
      exit 0
    fi
  fi
done
echo "Failed to download ngl.js."
exit 1
