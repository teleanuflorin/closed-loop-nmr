WORK=$(realpath "${WORK:-work}"); export WORK; cd "$(dirname "$0")/.."; export OMP_NUM_THREADS=1
for i in "$@"; do t=$(python -c "import json,sys;n=json.load(open('$WORK/cases/short_names.json'))['$i'][1].replace(chr(10),' ');print('$i, '+n)"); python make_case_figure.py $WORK/cases/$i "$t"; done
