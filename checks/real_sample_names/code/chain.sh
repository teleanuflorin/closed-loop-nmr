export OPENBLAS_NUM_THREADS=1 NATURE=/tmp/w/rs/cases_new
cd /tmp/w/rs; until [ "$(grep -l '^done' shapes_old.log shapes_new.log | wc -l)" = 2 ]; do sleep 5; done
for v in old new; do for d in cases_$v/*/; do c=$(basename $d); [ -e $d/library.npz ] || ln -s /tmp/w/full/cases/$c/library.npz $d/library.npz; done; done
echo "start $(date +%T)" >> chain.log
for n in 6 12 20; do for s in 1000 100; do for v in old new; do mkdir -p out_${v}_$s
SBD=/tmp/w/rs/$v TEN=/tmp/w/rs/$v/chefnmr2_ten_cases/code python3 $v/real_sample/test_mixed.py cases_$v out_${v}_$s $n $s >> out_${v}_$s.log 2>&1; echo "$v $s $n $(date +%T)" >> chain.log; done; done; done
