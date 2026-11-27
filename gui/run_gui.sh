#!/bin/bash
# Start the mesher GUI (localhost only unless --remote). Extra arguments go to server.py.
cd "$(dirname "$(readlink -f "$0")")/.." || exit 1
exec python3 gui/server.py "$@"
