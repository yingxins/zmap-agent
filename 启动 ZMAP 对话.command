#!/bin/bash
set -e
cd -- "$(dirname -- "$0")"
exec "${ZMAP_DIALOG_PYTHON:-/opt/anaconda3/bin/python3}" -B -u ./zmap_dialog.py "$@"
