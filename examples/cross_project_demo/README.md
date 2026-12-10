# 跨项目夹具

顶层 JSON 用于 PharmacoWeave 通用证据交换的接受与拒绝测试。

目录 `thera_review/archive/` 则由本机 TheraWeave `0.1.0.dev0` 的 `review-compounds` 命令实际写出。使用上游合成 demo 导入并运行评估，再把本目录保存的 `thera_review/input.json` 作为 `--compounds` 输入。清单中的 `software_fingerprint` 对应生成时的上游代码及 Schema。归档三个文件的 SHA-256 以原始字节计算。重建时运行时间和清单摘要可能变化。

合成输入有一项带上界的体外 IC50、一项预测 logP，以及另一个化合物的一条未审核记录。接收示例药物显式引用 `SYNTHETIC_DRUG`，只关联前两条。研究读数由独立的合成药理示例提供，保留零和缺测。[上游清单](thera_review/archive/manifest.json) · [复现命令](../../docs/interoperability.md#可复现的-cli-交接)

| 文件 | 期望 |
|---|---|
| `theraweave_predicted_admet.json` | 可作为 predicted 证据附带，不进入浓度表 |
| `omics_flux.json` | 可作为通量证据附带 |
| `omics_mislabeled_concentration.json` | 拒绝。通量不能标成药物浓度 |
| `ephys_endpoint.json` | 可读出，含同步误差，不移动剂量时钟 |
| `ephys_missing_sync.json` | 拒绝。缺少同步信息时不做对齐 |
