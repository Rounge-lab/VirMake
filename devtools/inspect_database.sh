#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 3 ] || [ "$#" -gt 4 ]; then
    echo "Usage: $0 {genomad|virsorter2|checkv} CONDA_PREFIX SCRATCH_DIR [THREADS]" >&2
    exit 2
fi

database=$1
prefix=$2
scratch=$3
threads=${4:-4}

case "$database" in
    genomad|virsorter2|checkv) ;;
    *)
        echo "ERROR: unsupported database: $database" >&2
        exit 2
        ;;
esac

case "$threads" in
    ''|*[!0-9]*)
        echo "ERROR: THREADS must be a positive integer" >&2
        exit 2
        ;;
esac

if [ "$threads" -lt 1 ]; then
    echo "ERROR: THREADS must be a positive integer" >&2
    exit 2
fi

test -d "$prefix"
test -d "$scratch"

prefix=$(CDPATH= cd -- "$prefix" && pwd)
scratch=$(CDPATH= cd -- "$scratch" && pwd)
work=$(mktemp -d "$scratch/virmake-${database}-inspect.XXXXXX")

echo "Work directory: $work"
echo "Installation and logs will be retained here."

# Capture package versions as well as the installer log.
conda list --prefix "$prefix" --json >"$work/environment.json"

case "$database" in
    genomad)
        mkdir -p -- "$work/database"

        conda run --no-capture-output --prefix "$prefix" \
            genomad download-database "$work/database" \
            >"$work/install.log" 2>&1
        ;;
    virsorter2)
        conda run --no-capture-output --prefix "$prefix" \
            virsorter setup -d "$work/database" -j "$threads" \
            >"$work/install.log" 2>&1
        ;;
    checkv)
        mkdir -p -- "$work/database"

        conda run --no-capture-output --prefix "$prefix" \
            checkv download_database "$work/database" \
            >"$work/install.log" 2>&1
        ;;
esac

find "$work/database" -maxdepth 3 -print \
    | LC_ALL=C sort >"$work/layout.txt"

find "$work/database" -type l -print \
    | LC_ALL=C sort >"$work/symlinks.txt"

# Report likely release metadata without assuming a particular layout.
find "$work/database" -type f \
    '(' -iname '*version*' -o -iname '*release*' ')' \
    -print | LC_ALL=C sort >"$work/version_files.txt"

# Check whether CheckV's installer already supplied the DIAMOND index.
find "$work/database" -type f -name 'checkv_reps.dmnd' \
    -print >"$work/checkv_indexes.txt"

printf '\nInstallation completed.\n'
printf 'Environment:      %s/environment.json\n' "$work"
printf 'Installer log:    %s/install.log\n' "$work"
printf 'Layout:           %s/layout.txt\n' "$work"
printf 'Version files:    %s/version_files.txt\n' "$work"
printf 'Symlinks:         %s/symlinks.txt\n' "$work"
printf 'CheckV indexes:   %s/checkv_indexes.txt\n' "$work"
