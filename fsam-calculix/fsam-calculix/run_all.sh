#!/usr/bin/env bash
# Full pipeline: decks -> CalculiX -> mesh convergence (GCI) -> ParaView series.
# Usage: bash run_all.sh            (all levels, several hours on 2 cores)
#        QUICK=1 bash run_all.sh    (L1-L3 thermal, L1-L3 stress; about 1.5 h on 2 cores)
set -euo pipefail
cd "$(dirname "$0")"

THREADS="${THREADS:-2}"
export OMP_NUM_THREADS="$THREADS" CCX_NPROC_EQUATION_SOLVER="$THREADS" \
       CCX_NPROC_STIFFNESS="$THREADS" CCX_NPROC_RESULTS="$THREADS"

if [[ "${QUICK:-0}" == "1" ]]; then
  TH="L1 L2 L3"; ME="L1 L2 L3"; TH_FINE=L3
else
  TH="L1 L2 L3 L4"; ME="L1 L2 L3"; TH_FINE=L4
fi

python3 run_study.py --thermal $TH --mech $ME --threads "$THREADS"
python3 convergence.py --thermal $(echo $TH | awk '{print $(NF-2), $(NF-1), $NF}') --mech $ME
python3 export_paraview.py runs/th_${TH_FINE}.inp runs/th_${TH_FINE}.frd paraview_thermal_${TH_FINE}
python3 export_paraview.py runs/mech_L3.inp runs/mech_L3.frd paraview_thermomech_L3
echo "Done. Open paraview_thermal_${TH_FINE}/series.pvd (+ tool/tool.pvd) in ParaView."
