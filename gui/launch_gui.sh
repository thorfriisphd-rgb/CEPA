#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
GUI="$ROOT/gui/CEPA_GUI_v05.gambas"

if [[ $# -ne 0 && $# -ne 2 ]]; then
    echo "Usage: $0 [PROJECT OUTPUT]"
    exit 1
fi

if [[ ! -f "$GUI" ]]; then
    echo "GUI not compiled. Run gui/build_gui.sh first."
    exit 1
fi

command -v gbr3 >/dev/null || {
    echo "ERROR: Gambas runtime not installed."
    exit 1
}

PYTHON="$(command -v "${CEPA_PYTHON:-python3}")" || {
    echo "ERROR: Python interpreter not found."
    exit 1
}

"$PYTHON" -c 'import Bio' || {
    echo "ERROR: Biopython is not installed."
    exit 1
}

export CEPA_ROOT="$ROOT"
export CEPA_PYTHON="$PYTHON"

if [[ $# -eq 2 ]]; then
    export CEPA_PROJECT="$(realpath -m -- "$1")"
    export CEPA_OUTPUT="$(realpath -m -- "$2")"
else
    export CEPA_PROJECT="${CEPA_PROJECT:-}"
    export CEPA_OUTPUT="${CEPA_OUTPUT:-}"
fi

exec gbr3 "$GUI"
