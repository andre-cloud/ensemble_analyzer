#!/usr/bin/env bash
# Run every input with ORCA 7. Usage: ORCA=/path/to/orca7/orca ./run_all.sh
set -u
ORCA=${ORCA:-$(command -v orca)}
cd "$(dirname "$0")"
"$ORCA" --version 2>/dev/null | head -1 || true
for dir in enan; do
  for inp in "$dir"/*.inp; do
    name=$(basename "$inp" .inp)
    ( cd "$dir" && "$ORCA" "$name.inp" > "$name.out" 2> "$name.err" )
    if grep -q "ORCA TERMINATED NORMALLY" "$dir/$name.out"; then s=OK; else s=FAIL; fi
    echo "$s  $dir/$name"
    # Compound jobs (AutoDeltaSCF) leave one set of files per step
    rm -f "$dir/$name"_Compound_* "$dir/$name".*.tmp* "$dir/$name".gbw "$dir/$name".densities* \
          "$dir/$name".property.txt "$dir/$name".AutoDeltaSCF_* "$dir/$name".err
  done
done
