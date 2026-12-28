#!/bin/bash
# L5: S6 (kappa_driver.py, unchanged) plus the site analysis for one material on the hf cluster.
#   sbatch --job-name=S6-<material> s6_hf.sbatch <material>
# Submission directory: analyze_kl_site.py, kl_equal_mass.py, and <material>/kl-dft-cpu/step6_kappa/ copied from jzzn.
# Two changes to kappa_config.json (the original is kept as kappa_config.jzzn.json):
#   source_fc -> null: the job-id check reads the copy of fc_fit_summary.json in the step directory, not the jzzn path;
#   mesh_conv_max_length 150 -> 100 (LMAX): the densest LBTE mesh is the 98 A tier (n = 29484 / 31752, 21 / 24 GB,
#   fits 40G). The next tier (122 A, n = 53703 > 32766) needs 115 GB with a 64-bit-integer LAPACK, or a dsyev of
#   about 43 h with a 32-bit one. If kappa is not converged at 98 A, go on with RTA, which needs little memory.
#SBATCH --partition=hfacexclu08
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=40G
#SBATCH --time=12:00:00
#SBATCH --output=%x-%j.out
set -euo pipefail
m=${1:?material}
top=${SLURM_SUBMIT_DIR:-$PWD}; s6=$top/$m/kl-dft-cpu/step6_kappa
if [ -z "${ENVDIR:-}" ]; then
  for d in ~/miniconda3 ~/anaconda3 ~/miniforge3 ~/mambaforge ~/.conda; do
    [ -x "$d/envs/atomate2_p_a/bin/python" ] && { ENVDIR=$d/envs/atomate2_p_a; break; }
  done
fi
export PATH="${ENVDIR:?atomate2_p_a not found; set ENVDIR}/bin:$PATH" OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-32}
export OMP_STACKSIZE=1G OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
echo "[env] host=$(hostname) env=$ENVDIR threads=$OMP_NUM_THREADS"
python -c "import phono3py, phonopy; print('phono3py', phono3py.__version__, 'phonopy', phonopy.__version__)"
# POST_ONLY=1: no BTE, only the analysis of the densest finished mesh. For a job that depends (afterany) on the
# main one, in case that one hits the time limit in its last step; does nothing if the analysis is already there.
if [ -n "${POST_ONLY:-}" ]; then
  [ -f "post/$m/S6_kappa_files.txt" ] && { echo "analysis already done, nothing to do"; exit 0; }
  # During the last step (neighbour cutoff on the final mesh) the driver keeps the files of the chosen cutoff in
  # cutoff_scan/cut3_<tag>/ and puts them back at the end; if it was killed there, put them back here.
  tag=$(python -c 'import json,sys; print(("%.2f" % float(json.load(open(sys.argv[1]))["chosen_cut"])).replace(".","p"))' "$s6/cutoff_selection.json")
  [ -f "$s6/kappa_summary.json" ] || cp -v "$s6/cutoff_scan/cut3_$tag"/kappa-m*.hdf5 "$s6/"
else
cd "$s6"
[ -f kappa_config.jzzn.json ] || cp kappa_config.json kappa_config.jzzn.json
python - <<'EOF'
import json, os
c = json.load(open("kappa_config.jzzn.json")); c["source_fc"] = None; c["mesh_conv_max_length"] = float(os.environ.get("LMAX", 100))
json.dump(c, open("kappa_config.json", "w"), ensure_ascii=False, indent=2)
EOF
python kappa_driver.py kappa_config.json
echo "S6_DONE $m"
cd "$top"
fi
python analyze_kl_site.py --mat "$m" --s5 "$s6" --s6 "$s6" --disp-yaml "$s6/phono3py_disp.yaml" --out "post/$m"
eqm() { python kl_equal_mass.py --mat "$m" --s5 "$s6" --s6 "$s6" --disp-yaml "$s6/phono3py_disp.yaml" --mesh "$@" --out "post/$m"; }
eqm ${MESH:-10 10 2}
if grep -q '"natural_ratio_match": false' "post/$m/${m}_kl_equal_mass.json"; then eqm ${MESH2:-13 13 3}; fi
for f in cutoff_selection.json kappa_summary.json kappa_vs_cutoff.json; do [ -f "$s6/$f" ] && cp "$s6/$f" "post/$m/S6_$f"; done
(cd "$s6" && find . -name 'kappa-m*.hdf5' -printf '%P %s\n' | sort) > "post/$m/S6_kappa_files.txt"
echo "KL_POST_DONE $m"
