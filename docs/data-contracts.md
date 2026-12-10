# 数据契约

研究、结果包和既有分析契约使用 `0.1.0`。暴露模拟与引擎交换契约使用 `0.2.2`，也接受 `0.2.1`。单药终点评价使用独立的 `pharmacoweave-endpoint-assessment` 和字符串版本 `"1"`。上游化合物审查归档另有自己的格式版本。当前 28 份 JSON Schema 由 Pydantic 模型导出。[终点报告字段及交接方式](interoperability.md)

```bash
python -m pharmacoweave.schema_export
```

导出的 Schema 清单：

- `schemas/result_bundle.schema.json`（`ResultBundleManifest`）
- `schemas/evidence_exchange.schema.json`（`EvidenceExchange`）
- `schemas/pharmacology_study.schema.json`（`PharmacologyStudy`）
- `schemas/analysis_records.schema.json`（`AnalysisRecords`，含 PK 参数渐近标准误与置信区间字段）
- `schemas/nca_config.schema.json`（`NcaConfig`，支持 `iv_bolus`、`iv_infusion`、`oral`、`subcutaneous`、`intramuscular` 单次连续采血设计）
- `schemas/urine_nca_config.schema.json`（`UrineNcaConfig`，尿药排泄配置，契约 `0.1.0`）
- `schemas/pd_records.schema.json`（`PdAnalysisRecords`，含 `EffectObservation`、`DirectEffectPair`、`EffectParameter`、`PredictedEffectRecord`）
- `schemas/dmpk_records.schema.json`（`InVitroAdmeSet`，含 `PhysiologicalScalingParams` 与 `IviveClearancePrediction`）
- `schemas/toxicology_records.schema.json`（`ToxEndpointSet`）
- `schemas/prediction_audit.schema.json`（`PredictionAuditReport`）
- `schemas/ingest_mapping.schema.json`（`IngestMappingConfig`，声明式异构实验室表格映射契约）
- `schemas/exposure_simulation.schema.json`（`ExposureSimulationResult`，单次、重复和稳态解析暴露，契约 `0.2.2`）
- `schemas/engine_exchange.schema.json`（`EngineResponse`，进程外参考引擎交换，契约 `0.2.2`）
- `schemas/caller_engine_run.schema.json`（`CallerEngineRun`，调用方进程外引擎槽的运行记录，契约 `0.1.0`）
- `schemas/log_parameter_summary.schema.json`（`LogParameterSummary`，两阶段对数参数汇总，契约 `0.1.0`）
- `schemas/physiology_table_check.schema.json`（`PhysiologyTableCheck`，通过的生理表校验，契约 `0.1.0`）
- `schemas/turnover_simulation.schema.json`（`TurnoverSimulation`，线性周转闭式解，契约 `0.1.0`）
- `schemas/steady_state_pbpk.schema.json`（`SteadyStatePbpk`，肝加一个组织的代数稳态，契约 `0.1.0`）
- `schemas/population_result_table.schema.json`（`PopulationResultTable`，调用方群体结果表，契约 `0.1.0`）
- `schemas/inhibited_turnover.schema.json`（`InhibitedTurnoverSimulation`，恒定抑制周转，契约 `0.1.0`）
- `schemas/concentration_turnover.schema.json`（`ConcentrationTurnoverSimulation`，浓度驱动周转，契约 `0.1.0`）
- `schemas/effect_compartment.schema.json`（`EffectCompartmentSimulation`，效应室曲线，契约 `0.1.0`）
- `schemas/effect_compartment_fit.schema.json`（`EffectCompartmentFitReport`，效应室 $k_{e0}$/$E_{\max}$/$EC_{50}$ 滞后估计报告，契约 `0.1.0`）
- `schemas/schedule_exposure.schema.json`（`ScheduleExposureResult`，显式不规则给药序列解析线性叠加预测，契约 `0.1.0`）
- `schemas/destructive_nca_config.schema.json`（`DestructiveNcaConfig`，破坏性采样队列窗口 NCA 配置，契约 `0.1.0`）
- `schemas/destructive_nca_result.schema.json`（`DestructiveNcaResult`，破坏性采样队列窗口 NCA 结果，契约 `0.1.0`）
- `schemas/three_compartment_recovery.schema.json`（`ThreeCompartmentRecovery`，三室无噪声回收，契约 `0.1.0`）

## 研究目录

| 文件 | 要求 |
|---|---|
| `study_metadata.json` | 必需 |
| `subjects.csv` / `.tsv` / `.parquet` | 必需，三者只能有一个 |
| `compounds` | 必需 |
| `analytes` | 必需 |
| `assays` | 必需 |
| `dosing_events` | 必需 |
| `biosamples` | 必需 |
| `observations` | 必需 |
| `identity_map` | 可省略 |
| `urine_collections` | 可省略。只在存在尿药采集时写出。列是 `collection_id`、`sample_id`、`interval_start_since_dose`、`interval_start_unit`、`volume`、`volume_unit`。体积缺失时两列都空，不写成 0。 |

编码为 UTF-8，不带 BOM。空单元格是缺失，不是 0。`qc_flags` 用 `|` 连接，条目本身不能含 `|`。绝对时间是带时区偏移的 ISO-8601 字符串；Parquet 里同样用字符串，避免各语言的 timestamp 时区不一致。

列顺序以 `pharmacoweave.core.tables` 为准。多一列或少一列都会在读入时失败。

### 主要列

受试者：`subject_id`、`study_id`、`group_id`、`species`、`sex`、`body_weight_value`、`body_weight_unit`。

给药：`dose_event_id`、`subject_id`、`compound_id`、`absolute_time`、`dose_value`、`dose_unit`、`route`、`formulation`、`infusion_duration`、`infusion_duration_unit`、`body_weight_normalized_value`、`body_weight_normalized_unit`。

样本：`sample_id`、`subject_id`、`collection_time_absolute`、`time_since_dose`、`time_since_dose_unit`、`dose_event_id`、`matrix`、`collection_site`、`timebase_id`、`is_predose`。

观测：`observation_id`、`sample_id`、`analyte_id`、`observation_type`、`status`、`raw_value`、`reported_value`、`numeric_value`、`unit`、`assay_id`、`qc_flags`、`exclusion_reason`、`replicate_id`、`assay_batch_id`、`analyte_form`。

`observation_type` 取 `concentration`、`effect`、`toxicity`。`status` 取 `quantified`、`BLQ`、`above_ULOQ`、`missing`、`invalid`。只有 `quantified` 同时拥有 `numeric_value` 和 `unit`。

### Phase 2 领域记录

- **PD 效应与 Emax**：`EffectObservation` 强制携带 `time_scale`、`dimension`、`exposure_ref` 和 `evidence_grade="observed"`；`EffectParameter` 记录 `value`、`unit`、`fixed`、`estimation_method` 及可选 `standard_error`、`ci_lower`、`ci_upper`、`ci_level`；模型预测点固定为 `evidence_grade="predicted"`。
- **体外 ADME、蛋白结合与探索性 IVIVE**：`InVitroAdmeRecord` 支持通透性（`cm/s` 等）、微粒体/肝细胞清除率（`uL/min/mg_protein`、`uL/min/million_cells`）、血浆/微粒体游离分数（`fu_plasma`、`fu_mic`，无量纲，规范化在 `(0, 1]` 范围）及全血/血浆比（`blood_to_plasma_ratio > 0`）；`InVitroAdmeSet` 扩展容纳调用方显式声明的物种生理缩放参数（`PhysiologicalScalingParams`）与 Well-Stirred 探索性预测（`IviveClearancePrediction`，锁定 `predicted` 等级）。拒绝体内血浆清除率单位 `L/h`。
- **毒理终点**：`ToxEndpoint` 必须引用 `dose_event_id` 或 `exposure_ref`，并携带非临床给药建议声明。
- **预测校准审计**：`PredictionAuditReport` 结构化呈现对比条目 `entries`（比值 $P/O$、折叠误差、$\log_{10}$ 误差、2/3 倍标记）、未匹配条目 `skipped`（含具体原因）及按 `measurement_type` 分组的 `summaries`（AFE、AAFE、2/3 倍比例与异常值数）。

### Phase 3 领域记录与跨尺度契约

- **声明式异构表映射（`IngestMappingConfig`）**：`tables` 字典定义各研究表的 `source_file`、`column_mapping`、`constants`、`value_transforms` 及 `delimiter`；摄取时自动计算每个原始物理文件的 SHA-256 摘要并注入 `study.source_files`。
- **跨尺度对齐终点（`AlignedEndpointRecord` & `MultiScaleAlignmentReport`）**：记录经时钟校准与受试者映射对齐后的电生理/组学终点，显式携带 `canonical_subject_id`、`dose_event_id`、`exposure_ref`、`timebase_id`、`sync_error_ms`，以及完整端到端可追溯路径 `traceability_path`（`dose -> exposure -> foreign PD endpoint -> source artifact`）。
- **结果包离线核验（`BundleVerificationResult`）与差异对比（`BundleDiffResult`）**：结构化输出结果包的哈希完整性诊断、Schema 依从性，以及跨运行两次结果包的元数据差异、文件树增删改状态与 Parquet 表数值相对误差。

### 浓度宽表

`wide_concentration` 是可选的顶层配置。每条输入行对应一个受试者和一条给药事件，`time_columns` 的键为浓度列名。值为数字时使用固定的相对时间，值为字符串时从指定列读取实际相对时间。两个 `tables` 映射共享同一份 CSV、TSV 或 Parquet 输入。

```yaml
wide_concentration:
  time_unit: h
  time_columns:
    Conc_30min: 0.5
    Conc_late: Actual_late_h
tables:
  biosamples:
    source_file: lab_pk.csv
    column_mapping:
      Subject: subject_id
      Dose: dose_event_id
    constants:
      matrix: plasma
      timebase_id: LAB-CLOCK
  observations:
    source_file: lab_pk.csv
    constants:
      analyte_id: DRUG-PARENT
      assay_id: LCMS-01
      unit: ng/mL
```

完整配置还需映射受试者、化合物、分析物、测定和给药。宽表导入根据给药绝对时间和相对时间生成配对的样本及观测记录，负时间标记为给药前。标识 `wide-r2-c5` 指向第 2 条数据记录、第 5 个原始列，行数从表头后的首条记录开始。观测保存单元格原始值和适用的数值字段。

给出采样时间时，空浓度格生成 `missing`，原始值留空。配对时间和浓度都为空时跳过该位置。有结果但缺少实际时间时报告错误。默认识别 `BLQ`、`<LLOQ`、`>ULOQ` 和 `NA`。如需自定义，`status_tokens` 可提供经确认的精确值映射并替换默认词表。数值零需按来源语义显式配置。状态识别会去掉两端空白，原始文本保留在 `raw_value`。

通过 CLI 导出规范研究目录时，`raw_source_files.json` 记录映射输入的哈希。重新读取规范目录运行 NCA 时，结果包的 `provenance/source_files.json` 包含原始输入及规范表的哈希。 [完整公开数据配置](../examples/data/flucloxacillin_fasting/ingest_mapping.yaml)

## 破坏性采样 NCA

`destructive-nca` 分析一个 `Subject.group_id`、一个 `analyte_id` 和一个 `matrix`。每个队列成员须有一次给药。给药途径、制剂、化合物和剂量基准须一致，输注还要求时长一致。可使用一致的给药绝对量或体重归一化量。所选基质内每个体只接受一份生物样本和一条指定分析物的浓度观测。同一受试者的其他基质可各自独立分析。

配置显式给出递增的 `nominal_times_h` 和匹配容差 `time_tolerance_h`。时点窗口须分离，每份样本的实际给药后时间须落入唯一窗口。首尾名义时点定义积分范围，所有已声明时点都参与完整性检查。实际时间原样保留在研究表，并以小时写入分析记录。浓度统一到 mg/L，体积浓度与摩尔浓度的换算沿用已有分子量规则。

每点使用可定量且未标注排除原因的独立个体计算算术均值、样本方差和有效人数。BLQ、超 ULOQ、缺失和无效值保留排除记录。任一名义时点无定量值时，AUC 和 SE 留空。每点都有定量值但某点仅有一个个体时，报告 AUC 并将 SE 留空。所有方差分量为零时记录 SE 为零，自由度留空。AUC 以 mg·h/L 表示，适用范围为声明的有限窗口。

从仓库根目录运行以下合成示例。每次使用新的输出目录。

```bash
python -m examples.destructive_sampling_case results/destructive-study
pharmacoweave destructive-nca results/destructive-study --config configs/nca_destructive_sampling.yaml --bundle results/destructive-nca
pharmacoweave verify-bundle results/destructive-nca
```

Python 入口为 `pharmacoweave.pk_nca.run_destructive_nca(study, config)`。CLI 输出 JSON，并可将同一结果保存到包内的 `analysis/destructive_nca.json`。结果包含原配置、名义时点、实际采样时间、样本与观测 ID、排除原因、AUC、SE、自由度和方法局限。个体是独立实验单位，结果是在队列层级产生的 `estimated` 记录。配置与结果分别由 [配置 Schema](../schemas/destructive_nca_config.schema.json) 和[结果 Schema](../schemas/destructive_nca_result.schema.json) 描述。

## 标识符与单位

标识符匹配 `^[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}$`。封闭单位词表的基准是小时、毫克药物、千克体重、升和摩尔，支持 `ug/mL`、`mg*h/L`、`L/h`、`mg/kg`、`1/h`、摩尔浓度（`fM`–`M`）、分子量（`g/mol`、`Da`、`kDa`）、`percent`、`fold`、`fraction`、`ratio` 等显式组合，未知原子（如 `IU`）被拒绝。常规 `convert()` 仅在同一量纲内换算；质量与摩尔量纲之间的互转必须通过 `convert_with_molecular_weight()` 或带正分子量的 `Compound.convert_quantity()` 显式执行。

## 结果包产物

`manifest.json` 的 `schema_name` 是 `pharmacology-result-bundle`，`quality_status` 固定为 `research_only`。

- 实验观测表：`experimental/concentration_observations.parquet`、`experimental/pd_observations.parquet`、`experimental/toxicology_observations.parquet`（研究原始表保持只读），以及可选传入的 `experimental/in_vitro_adme.parquet`、`experimental/tox_endpoints.parquet`。
- 派生与分析表（仅在对应分析运行后写出）：`analysis/derived_observations.parquet`、`analysis/nca_parameters.parquet`、`analysis/destructive_nca.json`、`analysis/urine_excretion.parquet`、`analysis/model_parameters.parquet`、`analysis/predictions.parquet`、`analysis/residuals.parquet`、`analysis/emax_parameters.parquet`、`analysis/emax_predictions.parquet`、`analysis/effect_compartment_fit.json`、`analysis/ivive_predictions.parquet`、`analysis/diagnostics.json`、`analysis/prediction_audit.json`、`analysis/exposure_simulation.json`、`analysis/schedule_exposure.json`、`analysis/accepted_record.json`。有尿药采集时另写 `experimental/urine_collections.parquet`。
- 诊断图（原生 SVG）：`figures/concentration_time.svg`、`figures/concentration_time_semilog.svg`、`figures/goodness_of_fit.svg`、`figures/residual_diagnostics.svg`、`figures/weighted_residuals.svg`、`figures/concentration_effect.svg`、`figures/effect_compartment_fit.svg`。
- 证据交换：`evidence/pharmacology_evidence.json`（自动汇集并经 `screen_exchange` 核验所有运行产出的 `estimated`、`predicted` 与体外/毒理 `observed` 证据）。

## 显式不规则给药模拟（`ScheduleExposureResult`）

`pharmacoweave.simulation.simulate_explicit_dosing_schedule` 支持有限条不规则剂量（`ScheduledDose`）、不等时间间隔与逐剂量输注时长，按解析线性叠加评估验证过的 1c/2c/3c 模型；`schedule_from_study_subject(study, subject_id)` 从已校验研究中按时间提取单一化合物与给药途径的序列。`steady_state=True`、倒序给药或过短模拟窗口均被拒绝。分片断点搜索精确求得 `Cmax`/`Tmax` 与超阈值累计时长，可附加相关性对数正态置信带，结果固定为 `evidence_type="predicted"` 且 `constitutes_dosing_recommendation=False`。CLI `pharmacoweave simulate` 根据请求是否含 `"schedule"` 自动分流；`accepted-record` 支持 `kind="explicit_schedule_exposure"`。

## 效应室 $k_{e0}$ 滞后链接估计（`EffectCompartmentFitReport`）

`pharmacoweave.pd_models.fit_effect_compartment`、`fit_study_effect_compartment` 与 `pharmacoweave.pkpd.fit_linked_effect_compartment` 在固定基线 `E0`、固定 `Hill` 系数与声明的一室静脉推注 PK（`Dose`、`CL`、`V`）下，使用去消去形式与多起点阻尼 Levenberg-Marquardt 联合估计 `ke0`、`Emax` 与 `EC50`（含渐近 SE 与 95% 对数尺度置信区间）。若缺乏明确先升后降滞后（峰前上升点不足、峰后洗脱不足、平缓响应、方向冲突或信息阵病态），严格返回 `DiagnosticStatus.FAIL` 且置空估计参数。`evidence_from_effect_compartment` 与 `collected` 证据交换区分估计参数（`estimated`）与预测效应/效应室浓度 $C_e(t)$（`predicted`）。CLI 新增 `pharmacoweave effect-fit`；`accepted-record` 支持 `kind="effect_compartment_fit"`。
