#!/bin/sh
# Draws the second set of figures, all of them, into ../figures-2, and writes
# the tables of the second version into ../tex/tables-2.
#
#     sh second/make.sh
#
# With LOOK=0.5 in front the solids are drawn coarser, for a quick look.
cd "$(dirname "$0")/.." || exit 1
for f in idea groups waiting order relaxation one_formula flows vortices cylinder \
         shock_step shock_inside shock_experiment speed_all speed_size accuracy_time relaxed beside \
         molecules where tables; do
  uv run python "second/$f.py" || exit 1
done
