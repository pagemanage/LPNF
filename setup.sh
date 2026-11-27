#!/usr/bin/env bash
# setup.sh - create a Python virtual environment for nprng.py and install gmpy2.
# Usage (from the folder that holds nprng.py):   bash setup.sh
# Afterwards run the program with:               ./nprng run 4^^3 5^^3
set -euo pipefail

cd "$(dirname "$0")"
VENV=".venv"

# 1. Find a Python 3.9+ interpreter
PY=""
for c in python3.13 python3.12 python3.11 python3.10 python3 ; do
  if command -v "$c" >/dev/null 2>&1 && "$c" -c 'import sys; sys.exit(sys.version_info < (3, 9))'; then
    PY="$c"; break
  fi
done
if [ -z "$PY" ]; then
  echo "Python 3.9 or newer not found."
  echo "Install it with:  xcode-select --install   (or: brew install python)"
  exit 1
fi
echo "Using $($PY --version) at $(command -v $PY)"

# 2. Create the venv (reuse it if it already exists)
if [ ! -d "$VENV" ]; then
  "$PY" -m venv "$VENV"
  echo "Created $VENV"
fi
"$VENV/bin/python" -m pip install --quiet --upgrade pip

# 3. Install gmpy2 (prebuilt wheels exist for Apple silicon; build from source as a fallback)
if ! "$VENV/bin/python" -m pip install --quiet gmpy2; then
  echo "Prebuilt gmpy2 not available, building from source."
  if command -v brew >/dev/null 2>&1; then
    brew install gmp mpfr libmpc
    PREFIX="$(brew --prefix)"
    CFLAGS="-I$PREFIX/include" LDFLAGS="-L$PREFIX/lib" "$VENV/bin/python" -m pip install --no-binary gmpy2 gmpy2
  else
    echo "Homebrew is needed to build gmpy2: https://brew.sh"
    exit 1
  fi
fi

# 4. Check it works
"$VENV/bin/python" - <<'EOF'
import gmpy2
assert gmpy2.is_prime(2**127 - 1)
print("gmpy2", gmpy2.version(), "OK")
EOF

# 5. Small launcher so you don't need to activate the venv
cat > nprng <<'EOF'
#!/usr/bin/env bash
DIR="$(cd "$(dirname "$0")" && pwd)"
exec "$DIR/.venv/bin/python" "$DIR/nprng.py" "$@"
EOF
chmod +x nprng

echo
echo "Done. Run for example:"
echo "  ./nprng run 4^^3 5^^3 2^^5 6^^3"
echo "  taskpolicy -b ./nprng run 2^^5     # efficiency cores only, extra quiet"
