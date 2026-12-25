#!/usr/bin/env bash
# Usage: bash reproduce_link.sh /absolute/result2612 /absolute/new_run
set -eu -o pipefail
R=$(realpath "$1")
mkdir "$2"
W=$(realpath "$2")
DB="$R/02_reference_DB/hapMLST_DB"
cd "$(dirname "$0")"
python3 mapping.py "$R" "$W/new" > "$W/map.log"
python3 - "$R" "$W/new" > "$W/remap.log" <<'PY'
import sys,mapping
from pathlib import Path
mapping.R,mapping.OUT=map(Path,sys.argv[1:])
mapping.cohort(('kpn','Asym_10-90PC_100x_rep38',100,'test'))
PY
test "$(find "$W/new" -name '*.bam' | wc -l)" -eq 95
for t in remapped archive;do
    python3 extract_panel.py "$R" "$W" "$t" > "$W/$t.log"
    if [ "$t" = archive ];then
        for key in ecoli__Asym_1-99PC_100x_rep1 kpn__Asym_10-90PC_100x_rep38;do
            if [ ! -e "$W/archive/$key.npz" ];then
                ln -s "../remapped/$key.npz" "$W/archive/$key.npz"
            fi
        done
        test "$(find "$W/archive" -name '*.npz' | wc -l)" -eq 2259
    fi
    python3 make_panel.py "$R" "$W" "$t" > "$W/$t.features.log"
done
for mode in dev test fastq;do python3 training.py "$W" "$mode" > "$W/$mode.log";done
python3 companion.py "$W" "$DB"
python3 summary_link.py "$W"
python3 cv_link.py "$W" "$DB"
python3 validate_panel.py "$W" "$DB"
for mode in linked fixed;do python3 verify_link.py "$W" "$DB" "$mode";done

