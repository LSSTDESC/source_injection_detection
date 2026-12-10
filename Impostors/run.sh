#!/bin/bash
# Test this folder end to end (as `bash run.sh` in SL_AGN/vX.Y). Run from Impostors/ on the RSP.
#
#   bash run.sh          execute notebooks 1-3 (~4 min); executed copies go to runs/run_sh/
#   bash run.sh grid     also a small pixel-injection run with scripts/run_grid.py (~10 min)
#
# Outputs stay under runs/ (gitignored), so the committed notebooks keep cleared outputs.
set -e
cd "$(dirname "$0")"

if ! python -c "import lsst.ip.diffim" 2>/dev/null; then
    source /opt/lsst/software/stack/loadLSST.bash
    setup lsst_distrib
fi

out=runs/run_sh
mkdir -p "$out"
for nb in notebooks/1_*.ipynb notebooks/2_*.ipynb notebooks/3_*.ipynb; do
    echo "== $nb"
    # executed from notebooks/, as when opened in Jupyter
    jupyter nbconvert --execute --to notebook --ExecutePreprocessor.timeout=1800 \
        --output-dir "$out" "$nb"
done

if [ "$1" == "grid" ]; then
    name=run_sh_grid
    echo "== scripts/run_grid.py ($name)"
    python scripts/run_grid.py plan --name $name --combos-per-type 1 --width-arcmin 2 --spacing-arcsec 20 --years 1
    python scripts/run_grid.py run --name $name -j 2 --limit 4 --control-every 2
    python scripts/run_grid.py collect --name $name
fi

echo "done: executed notebooks in $out/"
