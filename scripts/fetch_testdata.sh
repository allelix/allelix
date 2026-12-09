#!/usr/bin/env bash
set -euo pipefail

RELEASE_URL="https://github.com/allelix/allelix/releases/download/v2.0.0/test_data.tar.gz"
RELEASE_SHA256="723c8cf13cec288a5aa8172f248169affc685dc71ab2f71a42e0d0e62aba59b9"
GWAS_URL="https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip"
DEST="test_data"

verify_sha256() {
    local file="$1"
    local expected="$2"
    local actual=""
    if command -v sha256sum >/dev/null 2>&1; then
        actual="$(sha256sum "$file" | awk '{print $1}')"
    elif command -v shasum >/dev/null 2>&1; then
        actual="$(shasum -a 256 "$file" | awk '{print $1}')"
    else
        echo "Error: sha256sum or shasum is required to verify $file" >&2
        return 1
    fi
    if [ "$actual" != "$expected" ]; then
        echo "Error: SHA-256 mismatch for $file (expected $expected, got $actual)" >&2
        rm -f "$file"
        return 1
    fi
}

# Real genotype fixtures (from GitHub release asset)
if [ -d "$DEST/real" ] && [ -d "$DEST/transcoded" ]; then
    echo "Test data already present."
else
    echo "Downloading test data..."
    curl -fsSL --proto-redir =https -o test_data.tar.gz "$RELEASE_URL"
    verify_sha256 test_data.tar.gz "$RELEASE_SHA256"
    tar -xzf test_data.tar.gz
    rm test_data.tar.gz
    echo "Done. $(find test_data/real -type f | wc -l) files extracted."
fi

# GWAS Catalog (for @slow integration tests)
if [ -f "$DEST/gwas_catalog.zip" ]; then
    echo "GWAS Catalog already present."
else
    echo "Downloading GWAS Catalog (~66 MB)..."
    mkdir -p "$DEST"
    gwas_tmp="$DEST/gwas_catalog.zip.tmp.$$"
    trap 'rm -f "$gwas_tmp"' EXIT
    curl -fsSL --proto-redir =https -o "$gwas_tmp" "$GWAS_URL"
    python3 - "$gwas_tmp" <<'PY'
import sys, zipfile
with zipfile.ZipFile(sys.argv[1]) as zf:
    bad = zf.testzip()
if bad is not None:
    sys.exit(f"Corrupt ZIP member: {bad}")
PY
    mv "$gwas_tmp" "$DEST/gwas_catalog.zip"
    trap - EXIT
    echo "Done."
fi
