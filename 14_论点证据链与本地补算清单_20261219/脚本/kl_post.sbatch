#!/bin/bash
# L5: site/bond analysis and equal-mass control for one material, after its S6 job has finished.
#   sbatch --dependency=afterok:<S6 job> --kill-on-invalid-dep=yes kl_post.sbatch <material>
# Needs analyze_kl_site.py and kl_equal_mass.py in the submission directory; writes ./<material>/.
# Reads step5_fc and step6_kappa only; changes nothing there.
#SBATCH --partition=cpu192
#SBATCH --qos=regular
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00
#SBATCH --exclude=cu33
#SBATCH --job-name=kl-post
#SBATCH --output=%x-%j.out
set -euo pipefail
m=${1:?material}
ROOT=${ROOT:-/public/home/wangchao/A2B2Te5_kl_20261221/A2B2Te5_kl}
VENV=${VENV:-/public/home/wangchao/venvs/mace_cpu}
cd "${SLURM_SUBMIT_DIR:-.}"
export PATH="$VENV/bin:$PATH" OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
s5=$ROOT/$m/kl-dft-cpu/step5_fc s6=$ROOT/$m/kl-dft-cpu/step6_kappa
python -c "import phono3py, phonopy; print('phono3py', phono3py.__version__, 'phonopy', phonopy.__version__)"
python analyze_kl_site.py --mat "$m" --s5 "$s5" --s6 "$s6" --disp-yaml "$s6/phono3py_disp.yaml" --out "$m"
eqm() { python kl_equal_mass.py --mat "$m" --s5 "$s5" --s6 "$s6" --disp-yaml "$s6/phono3py_disp.yaml" --mesh "$@" --out "$m"; }
eqm ${MESH:-10 10 2}
if grep -q '"natural_ratio_match": false' "$m/${m}_kl_equal_mass.json"; then eqm ${MESH2:-13 13 3}; fi
for f in cutoff_selection.json kappa_summary.json queue.out queue.err; do [ -f "$s6/$f" ] && cp "$s6/$f" "$m/S6_$f"; done
(cd "$s6" && find . -name 'kappa-m*.hdf5' -printf '%P %s\n' | sort) > "$m/S6_kappa_files.txt"
echo "KL_POST_DONE $m"
