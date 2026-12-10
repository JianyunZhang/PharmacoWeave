# JSON Schema

这些文件由 Pydantic 模型导出。修改模型后运行：

```bash
python -m pharmacoweave.schema_export
```

测试会比较导出结果和这里的文件。直接编辑 JSON 会在 CI 中失败。

| 文件 | 模型 |
|---|---|
| `result_bundle.schema.json` | 结果包清单 |
| `evidence_exchange.schema.json` | 跨项目证据交换 |
| `endpoint_assessment.schema.json` | 已选药物的给药、药效与毒理覆盖、逐样本读数，以及可选的 TheraWeave 审查记录。独立契约版本为字符串 `"1"`。 |
| `pharmacology_study.schema.json` | 内存中的研究 |
| `endpoint_design.schema.json`、`endpoint_comparison.schema.json` | 两组主要终点设计、逐动物纳入决定和 Welch 置信区间 |
| `plate_protocol.schema.json`、`plate_response.schema.json` | 独立孔板实验的方案、原始孔、板内 QC 和相对效力 |
| `compound_comparison.schema.json` | 多研究受试物、条件、覆盖统计和结果包引用 |
| `qikprop_audit_design.schema.json`、`qikprop_audit.schema.json` | QikProp CSV 身份、条件、预测属性、匹配偏差及跳过原因 |
| `endpoint_family_design.schema.json`、`endpoint_family.schema.json` | 匹配对、整笼或独立受试者及多终点同时区间 |
| `gdsc_design.schema.json`、`gdsc_result.schema.json` | GDSC 原始孔筛选、板与实验日期对应关系及可估运行的重复性 |
| `fep_import.schema.json`、`glide_import.schema.json`、`desmond_import.schema.json`、`structural_outputs.schema.json` | 三类上游文件、实体映射、来源摘要、配体／边、姿势、逐帧 RMSD |
| `population_pk_design.schema.json`、`population_pk_fit.schema.json` | 单剂量一室随机截距群体模型的观测选择、边际估计与条件预测 |
| `perfusion_scenario.schema.json`、`dynamic_perfusion.schema.json` | 有门静脉选项的动态灌流模型输入、药量、浓度及质量守恒 |
| `marrow_scenario.schema.json`、`feedback_myelosuppression.schema.json` | 显式暴露区间驱动的五池骨髓反馈预测 |
| `analysis_records.schema.json` | 模型、拟合、NCA 和诊断记录 |
| `nca_config.schema.json` | 第一版 NCA 配置 |
| `destructive_nca_config.schema.json` | 破坏性采样队列和名义时点配置 |
| `destructive_nca_result.schema.json` | 队列有限窗口 AUC、SE、自由度与样本审计 |
| `schedule_exposure.schema.json` | 显式不规则给药序列解析叠加预测曲线、分段 Cmax/Tmax、超阈值时长与扰动分位数（契约 `0.1.0`） |
| `effect_compartment_fit.schema.json` | 固定 E0/Hill 与 1c 静脉推注 PK 下对 ke0、Emax、EC50 的联合拟合报告与可辨识性诊断（契约 `0.1.0`） |
