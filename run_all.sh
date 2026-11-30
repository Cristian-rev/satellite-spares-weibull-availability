#!/usr/bin/env bash
# Reproduces every table and figure of the paper. Total run time: about 7 minutes on a laptop.
set -euo pipefail
cd "$(dirname "$0")"
S=sim; F=figs; mkdir -p "$F" results
python3 $S/validate_table62.py $S | tee results/table3_validation.txt   # Table 3 (validation, ~10 s)
python3 $S/e1_geo.py           $S | tee results/table4_e1_geo.txt       # Table 4 (GEO slot, ~3 min)
python3 $S/e3_leo.py           $S | tee results/e3_leo_plane.txt        # Fig. 4 data (~20 s)
python3 $S/e3_decision_map.py  $S | tee results/e3_decision_map.txt     # Fig. 5 data (~4 min)
python3 $S/rq3_sensitivity.py  $S | tee results/rq3_sensitivity.txt     # Fig. 6 data (~5 s)
python3 $S/e4_smallsat.py      $S | tee results/table5_e4_smallsat.txt # Table 5 (~20 s)
python3 $S/fig_system_model.py $F                                       # Fig. 1
python3 $S/make_figures.py     $S $F                                    # Figs. 2, 3, 4, 6
python3 $S/fig_decision_map.py $S $F                                    # Fig. 5
mv $S/*_results.json $S/e3_decision_map.json results/ 2>/dev/null || true
echo "Done. Tables in results/, figures (TIFF 800 dpi + PNG) in figs/."
