#!/bin/bash
# L5: kl-dft-cpu 参数（由 make_kl_inputs.py 生成，不要手改）。
# 用法：先按任务单 L5 建项目、放 POSCAR、autozt init；再
#   P=<项目名> bash conf_set.sh
# 每条命令只写本材料、本步的项目 step.conf；最后用 conf 显示核对。
set -euo pipefail
: "${P:?set P to the AutoZT project prefix, e.g. P=A2B2Te5_kl}"

# ---- Sn2Sb2Te5
autozt -tt kl-dft-cpu -p "$P/Sn2Sb2Te5" -j step1_std_opt conf --set "params.FUNC=pbe-d3" --set "params.PHONON_SOC=off" --set "params.POTCAR_VARIANT=Sb:Sb,Te:Te,Sn:Sn_d"
autozt -tt kl-dft-cpu -p "$P/Sn2Sb2Te5" -j step4_disp conf --set "params.SUPERCELL=4 4 1" --set "params.OVERSAMPLE=4"
autozt -tt kl-dft-cpu -p "$P/Sn2Sb2Te5" -j step5_fc conf --set "params.FIT_ENGINE=phono3py" --set "params.FC_CALC=symfc"
autozt -tt kl-dft-cpu -p "$P/Sn2Sb2Te5" -j step6_kappa conf --set "params.SOLVER=phono3py" --set "params.BTE_METHOD=lbte"
autozt -tt kl-dft-cpu -p "$P/Sn2Sb2Te5" -j step1_std_opt conf
autozt -tt kl-dft-cpu -p "$P/Sn2Sb2Te5" -j step4_disp conf
autozt -tt kl-dft-cpu -p "$P/Sn2Sb2Te5" -j step5_fc conf
autozt -tt kl-dft-cpu -p "$P/Sn2Sb2Te5" -j step6_kappa conf

# ---- Sn2Bi2Te5
autozt -tt kl-dft-cpu -p "$P/Sn2Bi2Te5" -j step1_std_opt conf --set "params.FUNC=pbe-d3" --set "params.PHONON_SOC=off" --set "params.POTCAR_VARIANT=Bi:Bi_d,Te:Te,Sn:Sn_d"
autozt -tt kl-dft-cpu -p "$P/Sn2Bi2Te5" -j step4_disp conf --set "params.SUPERCELL=4 4 1" --set "params.OVERSAMPLE=4"
autozt -tt kl-dft-cpu -p "$P/Sn2Bi2Te5" -j step5_fc conf --set "params.FIT_ENGINE=phono3py" --set "params.FC_CALC=symfc"
autozt -tt kl-dft-cpu -p "$P/Sn2Bi2Te5" -j step6_kappa conf --set "params.SOLVER=phono3py" --set "params.BTE_METHOD=lbte"
autozt -tt kl-dft-cpu -p "$P/Sn2Bi2Te5" -j step1_std_opt conf
autozt -tt kl-dft-cpu -p "$P/Sn2Bi2Te5" -j step4_disp conf
autozt -tt kl-dft-cpu -p "$P/Sn2Bi2Te5" -j step5_fc conf
autozt -tt kl-dft-cpu -p "$P/Sn2Bi2Te5" -j step6_kappa conf

# ---- Pb2Sb2Te5
autozt -tt kl-dft-cpu -p "$P/Pb2Sb2Te5" -j step1_std_opt conf --set "params.FUNC=pbe-d3" --set "params.PHONON_SOC=off" --set "params.POTCAR_VARIANT=Sb:Sb,Te:Te,Pb:Pb_d"
autozt -tt kl-dft-cpu -p "$P/Pb2Sb2Te5" -j step4_disp conf --set "params.SUPERCELL=4 4 1" --set "params.OVERSAMPLE=4"
autozt -tt kl-dft-cpu -p "$P/Pb2Sb2Te5" -j step5_fc conf --set "params.FIT_ENGINE=phono3py" --set "params.FC_CALC=symfc"
autozt -tt kl-dft-cpu -p "$P/Pb2Sb2Te5" -j step6_kappa conf --set "params.SOLVER=phono3py" --set "params.BTE_METHOD=lbte"
autozt -tt kl-dft-cpu -p "$P/Pb2Sb2Te5" -j step1_std_opt conf
autozt -tt kl-dft-cpu -p "$P/Pb2Sb2Te5" -j step4_disp conf
autozt -tt kl-dft-cpu -p "$P/Pb2Sb2Te5" -j step5_fc conf
autozt -tt kl-dft-cpu -p "$P/Pb2Sb2Te5" -j step6_kappa conf

# ---- Pb2Bi2Te5
autozt -tt kl-dft-cpu -p "$P/Pb2Bi2Te5" -j step1_std_opt conf --set "params.FUNC=pbe-d3" --set "params.PHONON_SOC=off" --set "params.POTCAR_VARIANT=Bi:Bi_d,Te:Te,Pb:Pb_d"
autozt -tt kl-dft-cpu -p "$P/Pb2Bi2Te5" -j step4_disp conf --set "params.SUPERCELL=4 4 1" --set "params.OVERSAMPLE=4"
autozt -tt kl-dft-cpu -p "$P/Pb2Bi2Te5" -j step5_fc conf --set "params.FIT_ENGINE=phono3py" --set "params.FC_CALC=symfc"
autozt -tt kl-dft-cpu -p "$P/Pb2Bi2Te5" -j step6_kappa conf --set "params.SOLVER=phono3py" --set "params.BTE_METHOD=lbte"
autozt -tt kl-dft-cpu -p "$P/Pb2Bi2Te5" -j step1_std_opt conf
autozt -tt kl-dft-cpu -p "$P/Pb2Bi2Te5" -j step4_disp conf
autozt -tt kl-dft-cpu -p "$P/Pb2Bi2Te5" -j step5_fc conf
autozt -tt kl-dft-cpu -p "$P/Pb2Bi2Te5" -j step6_kappa conf

