# pheasy-gpu 50a39a3 冒烟测试（Pb₂Bi₂Te₅ 4×4×1 归档帧；2026-12-27）

- 旧版：editable 安装 `/home/wangchaoyue852/software/pheasy-gpu-gh`，`pheasy-gpu --version` = **PHEASY 0.0.2**，`pip show pheasy-gpu` 显示 Editable project location 同一路径；git HEAD = **c53db36**（`claude/gifted-sagan-mh91lt` 分支，status 干净）；旧归档 `pheasy_f_6p76.log` 启动 banner 版本行也是 **0.0.2**（日志无提交号）。
- 升级：用 git bundle 把 50a39a3（main）送到 3090，`git checkout 50a39a38dc3f5c711a699ba39258598ee298cf96`；升级后 `git rev-parse HEAD` = 50a39a38…，status 干净，`pip show` 仍为 editable 指向 `/home/wangchaoyue852/software/pheasy-gpu-gh`，`pheasy-gpu --version` = 0.0.2（版本号未变）。
- 测试目录（主项目外）：`/home/wangchaoyue852/work/A2B2Te5_lone_pair/21_pheasy_regress/Pb2Bi2Te5/`，复制 4×4×1 归档帧 + `step3_nac/vasprun.xml`，用试点同一驱动/配置（`--dim 4 4 1 -w 3 --c3 6.0 --eps 0.001 -f --ndata 24 --full_ifc -l ALASSO --hdf5 --seed 666666 --cv 5 --nmu 40 --mu_min -8 --mu_max -5 --max_iter 100000 --tol 1e-05`）；作业 **16786**（`pheasy_regress_ph16`），COMPLETED，Elapsed 00:04:33，MaxRSS 1,593,944 K。
- 对照旧归档（`step5_fc_4x4x1_archive`）：
  - 拟合误差：旧 RMSE **0.7407 meV/Å** / 相对 **0.9475 %**，CV RMSE 0.8959 meV/Å，`alpha_opt=8.64e-12`；新 RMSE **0.7453 meV/Å** / 相对 **0.9533 %**，CV RMSE 0.8715 meV/Å，`alpha_opt=5.87e-11`；`free_ifcs=1605` 两者相同；各档 c3 误差（4.55/5.07/5.67/6.14/6.76 Å）旧 0.009475（相对），新 0.009533（相对），每档 RMSE 0.74→0.75 meV/Å，变化很小。
  - 最低频率：旧 raw **−0.469 THz**（archive `min_freq_THz`；旧 archive 未生成 BORN，NAC 频率来自旧诊断约 −0.14 THz）；新 **raw −0.475 THz，NAC −0.144 THz**（`queue.out`：no-NAC −0.475、NAC −0.144；A 点，off_gamma）；稳定判据 fail 与旧一致（4×4×1 本就有虚频，冒烟目的只是验新版/驱动）。
  - 输出文件照旧：顶层 `fc2.hdf5`、`fc3.hdf5`，各档 `cutoff_scan/cut3_*/fc2.hdf5`、`fc3.hdf5`，以及 `kl_bundle/`（23 文件）；注意旧/新都没有 `phono3py/cut3_*/` 目录（S5 实际路径是 `cutoff_scan/cut3_*/`），本次新跑还多生成了 `BORN`（来自 step3_nac；旧 archive 没有），`kl_bundle/` 内容完整。未崩、未缺文件。
- 结论：新版 50a39a3 与当前 AutoZT S5 驱动/fit_config 兼容；只换版本带来的拟合误差变化约 0.006 % 相对误差，最低频率 raw 变化约 0.006 THz，NAC 与旧诊断一致（−0.144 vs 约 −0.14 THz）。可以继续 4×4×2/4×4×1 拟合（后续两个 Bi 与三个 4×4×1 均用 50a39a3）。
