export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
WORK=$(realpath "${WORK:-work}"); export WORK; cd "$(dirname "$0")/.."
for i in $(python -c "import json;print(*[x['id'] for x in json.load(open('$WORK/run/selected.json'))])"); do
  [ -f $WORK/cases/$i/runs.json ] || python run_case.py $WORK/cases/$i 4 1000 1600 50 --all > $WORK/cases/$i/log.txt 2>&1
done
echo ALLDONE >> $WORK/run/all.log
