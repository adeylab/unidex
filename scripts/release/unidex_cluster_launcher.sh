#!/bin/bash
unset LD_PRELOAD LD_LIBRARY_PATH PYTHONHOME PYTHONPATH
root=$(cd -- "$(/usr/bin/dirname -- "$(/usr/bin/readlink -f -- "$0")")/.." && pwd -P) || exit 1
export UNIDEX_ROOT="$root"
export UNIDEX_ENV=/home/groups/ravnica/env/unidex
export UNIDEX_PYTHON="$UNIDEX_ENV/bin/python"
export LD_LIBRARY_PATH="$UNIDEX_ENV/lib"
exec "$root/bin/unidex.real" "$@"
