#!/bin/sh
cd "$(dirname "$0")" || exit 1

for python in .venv-app/bin/python python3.11 /usr/local/bin/python3.11 python3.12 python3.13 python3.10 python3 python; do
    if "$python" -c 'import sys; sys.exit(sys.version_info < (3, 10))' 2>/dev/null; then
        exec "$python" scripts/launch.py "$@"
    fi
done

echo "Install Python 3.11 from python.org, then open this launcher again." >&2
exit 1
