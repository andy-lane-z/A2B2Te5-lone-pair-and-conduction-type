# 4×4×2 的 S4 记录（两个 Bi）

- 材料：Pb₂Bi₂Te₅、Sn₂Bi₂Te₅（4×4×2，288 原子；16 个位移帧 + 1 个参考帧 `disp-00000`；KPOINTS 3×3×1；PBE-D3 无 SOC ISYM=0）。
- 本目录文件：`phono3py_disp.yaml`、`disp_plan.json`、`INCAR`、`KPOINTS`、`SPOSCAR`、`POSCAR`（INCAR/KPOINTS 取自 `disp-00000`）。
- **sacct 核时合计（CPUTimeRAW 求和，含超时与节点故障的作业/重投）**：
  | 材料 | 作业数 | CPUTimeRAW 合计 | 折合 |
  |---|---|---|---|
  | Pb₂Bi₂Te₅ | 27 | 50,351,316 s | **13,986.5 core-h** |
  | Sn₂Bi₂Te₅ | 20 | 26,558,496 s | **7,377.4 core-h** |
- 逐作业 `sacct` 见 `sacct_all.txt`（JobID / JobName / State / Elapsed / CPUTimeRAW / MaxRSS）。
- 注：PbBi 含 6303763（参考帧重投）、6304129/6324526/6326870/6335529–6335533（重投帧）；SnBi 含 6362313–6362315（NODE_FAIL 重投）。
