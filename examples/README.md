# 例子

`data/iv_bolus_single_dose/` 是可校验的无噪声合成 PK 研究。`data/iv_bolus_noisy/` 是同一结构上的带噪声曲线，用来核对加权拟合。`direct_effect_and_evidence.py` 是无噪声直接效应 Emax，外加体外 ADME 和一条毒理记录。`cross_project_demo/` 是证据交换夹具，包含应当接受和应当拒绝的文件。

[氟氯西林公开基准](data/flucloxacillin_fasting/README.md) 提供 12 位受试者的空腹单次口服数据、宽表映射、独立 NCA 参考，以及 CLI 复现命令。[端到端 Notebook](flucloxacillin_fasting_nca.ipynb) 展示宽表导入、质控、逐人 NCA 数值核对和结果包导出。

[破坏性采样 NCA 示例](../docs/data-contracts.md#破坏性采样-nca) 使用合成组织浓度，演示名义时点匹配、队列均值 AUC、标准误及逐样本审计。

`explicit_schedule_demo.py` 演示不等剂量、不等间隔和独立输注时长的解析线性叠加模拟；`effect_compartment_fit_demo.py` 演示固定 `E0`、`Hill` 与一室静脉推注 PK 下对 `ke0`、`Emax`、`EC50` 的联合估计。

合成示例可以用命令行校验。

```bash
pharmacoweave validate examples/data/iv_bolus_single_dose --strict
```
