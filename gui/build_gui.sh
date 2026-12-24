#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PROJECT="$ROOT/gui/CEPA_GUI"
TARGET="$ROOT/gui/CEPA_GUI_v05.gambas"

for cmd in gbc3 gba3; do
    command -v "$cmd" >/dev/null || {
        echo "ERROR: $cmd not installed."
        exit 1
    }
done

echo "Building CEPA v0.5 desktop application"

gbc3 -a -g "$PROJECT"
gba3 -o "$TARGET" "$PROJECT"

echo "PASS: GUI compiled successfully"
echo "Executable: $TARGET"
