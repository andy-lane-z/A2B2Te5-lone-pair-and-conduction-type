# POTCAR 不放在仓库里（2026-12-28 移除）

VASP 的 POTCAR 受许可限制，不能放在公开仓库。原来跟踪的 12 个文件（四个材料，每个三份，内容相同）已移除：

- `materials/<m>/POTCAR`
- `materials/<m>/ke-dft-cpu/result/step3_uniform/POTCAR`
- `materials/<m>/ke-dft-cpu/result/step8.2_mass/POTCAR`

需要时从有许可的 VASP 势库按下表的顺序拼接，再核对 sha256（整个文件）。集群上的原件：jzzn `/public/home/wangchao/ke_work/<m>/ke-dft-cpu/step3_uniform/POTCAR`。

| 材料 | 顺序与版本（TITEL） | 价电子数 ZVAL | 字节 | sha256 |
|---|---|---|---|---|
| Sn2Sb2Te5 | PAW_PBE Sb 06Sep2000 / PAW_PBE Te 08Apr2002 / PAW_PBE Sn_d 06Sep2000 | 5 / 6 / 14 | 666913 | `eb742db71183e04ab5c9d59e52730493bf60cf7f1f28dc11638ff07fa7090ecf` |
| Sn2Bi2Te5 | PAW_PBE Bi_d 06Sep2000 / PAW_PBE Te 08Apr2002 / PAW_PBE Sn_d 06Sep2000 | 15 / 6 / 14 | 688295 | `b747260942d7a17d4968c808aa0758ef6a3502fc2761ab0efa5cf4358076082b` |
| Pb2Sb2Te5 | PAW_PBE Sb 06Sep2000 / PAW_PBE Te 08Apr2002 / PAW_PBE Pb_d 06Sep2000 | 5 / 6 / 14 | 666268 | `0757924e21929a9cbeddaf83954060990f7d7b81fdd633f70672f6851bbf49b6` |
| Pb2Bi2Te5 | PAW_PBE Bi_d 06Sep2000 / PAW_PBE Te 08Apr2002 / PAW_PBE Pb_d 06Sep2000 | 15 / 6 / 14 | 687650 | `cf6da00e6f9e5e364faf6e96cb1dba2c8eab11d55d833652878e5ac565ba2b3f` |

- 用到 POTCAR 的脚本只有 `11_续算审计_DeepSeek/scripts/audit_inventory.py`，它从中读 ZVAL；结果已经存档，重跑前先把文件放回 `step3_uniform/`。
- `.gitignore` 已排除 `POTCAR`、`POTCAR.*`，不会再被 `git add` 带进来。
- 旧提交里仍有这 12 个文件；没有改写历史。
