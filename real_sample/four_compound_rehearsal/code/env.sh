# Paths for the rehearsal scripts. SBD points at the repository, so that the scripts find real_sample and chefnmr2_ten_cases.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONWARNINGS=ignore
export SBD="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
export SHIFTTAB="$SBD/real_sample/shift_table_1H.pkl" TEN="$SBD/chefnmr2_ten_cases/code"
