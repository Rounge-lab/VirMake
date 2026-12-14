#!/usr/bin/env bash
set -euo pipefail

url="https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.1.genomic.fna.gz"

tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT

file="$tmpdir/viral.1.1.genomic.fna.gz"

curl --fail --location --output "$file" "$url"

printf '\nSHA-256 of the compressed download:\n'
if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$file"
else
    shasum -a 256 "$file"
fi
