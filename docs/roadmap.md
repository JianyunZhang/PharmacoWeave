# 路线

阶段按科学验收切片，不按日历。

## 已完成：Phase 0 骨架（0.0.1）

- 可安装的 `pharmacoweave` 包、CI、MIT 许可和引用文件。
- 研究实体、封闭单位、关系校验、BLQ 策略。
- 合成静脉推注例子和严格校验。
- 结果包、HTML 校验清单、JSON Schema。
- 跨项目证据守卫和 NCA 配置拒绝超范围设计。
- 一室静脉推注解析解。

## 已完成：第一种 NCA 和一室静脉拟合（0.0.2）

- 单次静脉推注、连续采血、linear-up/log-down。
- 终末相规则 `pharmacoweave.lambda_z.adjusted_r2.v1`。点数不足或 adjusted R² 不够时不报告 λz、t½、AUC∞。
- 外推比例超过配置上限时保留数值，并由 `auc_inf_is_reportable` 返回 false。
- 对数线性拟合回收 CL 与 V。斜率不下降时诊断为失败，不输出清除率。
- 结果包在传入 NCA 结果后写出参数表和浓度–时间图，`analysis_executed` 为 true。

## 已完成：残差图、加权拟合和冻结 NCA 参考（0.0.3）

- 一室静脉推注拟合写出观测值–预测值和残差–时间 SVG。BLQ 不进入图，也不画成 0。
- 加权非线性最小二乘（权重 `1/y` 和 `1/y^2`）在带噪声合成曲线上回收 CL 与 V。浓度不下降或参数不可辨识时诊断为失败，不输出清除率。对数线性拟合仍然可用。
- `tests/regression/iv_bolus_quiet_nca.json` 是无噪声静脉推注 NCA 的第二份冻结参考。相对误差上限写在 `docs/validation.md`。这份数字用十进制独立算出，不把 PKNCA 或 Phoenix 引进依赖。

## 已完成：直接效应、体外 ADME、毒理记录和证据往返（0.0.4）

- 效应观测带时间尺度（`direct`、`interval`、`time_to_event`）和量纲（`fraction`、`percent`、`concentration`、`rate`、`time`）。它引用一条暴露，不把预测写成实测。
- 直接效应 Emax：基线固定，Hill 系数固定为 1。浓度–效应对不足、效应不随浓度变化、或声明方向与 Emax 符号相反时，诊断为失败，不输出 EC50。AUC 和 Cmax 不能当作这个模型的浓度。滞后和间接反应不估计。
- 体外 ADME 记录：通透性（`cm/s`、`um/s`、`nm/s`）、微粒体清除率（`uL/min/mg_protein`）和肝细胞清除率（`uL/min/million_cells`）。`L/h` 会被拒绝。不做体内外推。
- 毒理终点链接剂量事件或暴露 id。不能生成临床给药建议。
- `PharmacologyEvidence` 用 `derived_from` 指向剂量、暴露或拟合。预测 ADMET 在往返后仍是 `predicted`。不导入 TheraWeave。

## 已完成：统计加固与 Phase 2 全链路收口（0.0.5）

- **直接效应与 Sigmoid Emax 原始尺度非线性拟合**：将默认估计器升级为原始效应尺度的阻尼 Levenberg–Marquardt 非线性最小二乘（`direct_emax_nls_v1` / `sigmoid_emax_nls_v1`），消除双倒数线性化的低浓度噪声放大以及带噪低浓度观测略低于基线 `E0` 时的拒算脆弱性；开放可选 Sigmoid Hill 系数估计（`fit_sigmoid_emax` / `estimate_hill`），同时保留 `method="linearized"` 供对比。高浓度平台未覆盖、过渡区缺失观测、海森曲率比退化或效应方向矛盾时诊断为失败，不输出 `EC50` 与 `hill`。
- **参数渐近标准误与 95% 置信区间**：基于收敛点 $J^T W J$ 协方差矩阵、Student-$t$ 分位数与正参数对数尺度 Delta 变换，为一室加权非线性拟合（`CL`、`V`）与直接/Sigmoid Emax（`Emax`、`EC50`、`hill`）填充 `standard_error`、`ci_lower`、`ci_upper` 和 `ci_level=0.95`；自由度不足或海森矩阵奇异时保持空值并记录警告。
- **半对数图、加权残差图、浓度–效应图与 CLI 解耦**：新增半对数浓度–时间 SVG（标示 LLOQ 虚线、拟合叠加曲线与终末相选点框）、加权相对残差–时间 SVG 及浓度–效应拟合 SVG；解除 `pharmacoweave nca --bundle` 对 `fit_iv_bolus` 的默认隐式耦合（可通过 `--with-fit` 显式开启）。
- **Phase 2 结果包落盘、Schema 导出与派生/平行样收口**：结果包新增 `analysis/derived_observations.parquet`、`analysis/emax_parameters.parquet`、`analysis/emax_predictions.parquet`、`experimental/in_vitro_adme.parquet`、`experimental/tox_endpoints.parquet`，并自动汇总核验写入 `evidence/pharmacology_evidence.json`；同步生成 `pd_records.schema.json`、`dmpk_records.schema.json`、`toxicology_records.schema.json`；在 `core/profiles.py` 提供 `collapse_replicates` 可审计算术/几何均值聚合与 CV% 统计，并补齐 `pharmacoweave emax` CLI 子命令。

## 已完成：血管外给药、恒速输注与二室模型（0.0.6，Phase 1 余量收口）

- **单次血管外给药（`oral` / `subcutaneous` / `intramuscular`）与静脉恒速输注（`iv_infusion`）NCA**：血管外给药以 `(0, 0)` 作为起点积分，不执行静脉 `C0` 反向外推，终末相候选窗口限制在 `t > Tmax`，生物利用度 `F` 未知时强制报告表观参数 `CL/F`（`CL_over_F`）与 `Vz/F`（`Vz_over_F`）；静脉恒速输注强制核验正 `infusion_duration`，终末相限制在 `t >= max(Tmax, infusion_duration)`。两类设计均在 `tests/regression/oral_quiet_nca.json` 与 `tests/regression/iv_infusion_quiet_nca.json` 建立 50 位十进制独立手算冻结参考。
- **一室血管外吸收拟合与二室静脉推注拟合**：在 `pk_models` 中新增一室一级吸收加权非线性拟合（`ka`、`CL/F`、`V/F`）及二室静脉推注双指数加权非线性拟合（`CL`、`V1`、`Q`、`V2`），填充渐近标准误与对数尺度 95% 置信区间；吸收相缺失、`ka ≈ ke` 发生 flip-flop 不可辨识，或二室快慢相坍缩为单指数时强制诊断为 `fail` 并撤回参数估计。
- **显式分子量浓度与剂量换算**：词表新增摩尔浓度（`fM`–`M`）、`fmol` 与分子量（`Da`、`kDa`）原子，仅在显式传入正 `Compound.molecular_weight` 时通过 `convert_with_molecular_weight` / `Compound.convert_quantity` 开放质量与摩尔量纲互转；缺失分子量或调用常规 `convert()` 时继续拒绝自动互转。

## 已完成：蛋白结合、显式假设 IVIVE 与预测偏差审计（0.0.7，Phase 2 余量收口）

- **蛋白结合与全血/血浆分配比记录**：在 `dmpk` 中新增血浆游离分数（`fu_plasma`）、微粒体非特异性结合分数（`fu_mic`）与全血/血浆浓度比（`blood_to_plasma_ratio`）记录；单位词表补充 `fraction` 与 `ratio` 映射，校验无量纲数值边界（`fu` 规范化为 `(0, 1]`，`blood_to_plasma_ratio > 0`），维持拒绝血浆清除率单位与未实测行无数值等安全规则。
- **显式生理假设的研究级探索性 IVIVE**：在 `dmpk/ivive.py` 中实现 Well-Stirred 肝清除率预测（`predict_hepatic_clearance_well_stirred`）；仅在调用方显式传入物种生理缩放参数（`PhysiologicalScalingParams`：体重、肝重、肝血流 $Q_H$、微粒体蛋白含量 MPPGL 或肝细胞密度 HPGL，核心库绝不包含隐式物种默认表）以及结合参数（`fu_plasma`、`fu_inc`、`blood_to_plasma_ratio`，标量输入显式记录为假设）时完成推导。输出强制标记 `evidence_grade="predicted"` 并附带显式假设与局限性，不混入实测/估算体内 `CL`，`scale_to_in_vivo_clearance` 维持拒绝单记录缩放，`human_starting_dose_from_ivive` 坚决拒绝给出首次人体或安全给药推荐。
- **先验预测与后验实测校准审计**：在 `diagnostics/prediction_audit.py` 中实现先验预测与体内估算参数的双向折叠误差校准审计（`audit_study_predictions` / `audit_evidence_predictions`）；输出比值 $P/O$、对称折叠误差 $\max(P/O, O/P)$、$\log_{10}$ 误差、2 倍/3 倍阈值标记以及按 `measurement_type` 分组的 AFE、AAFE 诊断，防止跨参数正负偏差相互抵消；严格语义隔离绝对清除率与表观清除率（$CL$ vs $CL/F$）、体积与表观体积（$V$ vs $V/F$）、通用参数与两室参数（排除 $Q$、$V2$）以及母药与代谢物，输入证据保持严格只读不可变。
- **命令行与结果包全链路贯通**：新增 `pharmacoweave ivive` 与 `pharmacoweave audit-predictions` CLI 子命令；结果包持久化 `analysis/ivive_predictions.parquet` 与 `analysis/prediction_audit.json`，HTML 验证报告呈现探索性 IVIVE 与预测审计诊断表格；导出并冻结 `schemas/prediction_audit.schema.json`。

## 已完成：Phase 3 组学与电生理终点对齐、声明式映射与结果包核验（0.1.0）

- **研究目录观测向药效与毒理终点的显式桥接**：建立研究表 `observations`（`effect`、`toxicity`）到 `EffectObservation` 与 `ToxEndpoint` 的显式桥接转换（`PharmacologyStudy.bridge_effects` / `bridge_toxicology`）；自适应解析关联 `Biosample`、`DoseEvent`、`Assay` 及给药时间差与生物基质，智能推导量纲，自动附加强制性 `RESEARCH_USE_LIMITATION` 与 `TOX_RESEARCH_LIMITATION`，并支持细粒度参数重载。
- **跨尺度时序对齐与端到端可追溯示范流**：在 `integrations/alignment.py` 中交付跨项目完整可追溯链条：`dose_event → exposure → EphysWeave / OmicsWeave PD endpoint → source artifact`。对齐流程强制执行：① 跨项目受试者标识在 `identity_map` 中必须存在且通过审核（`review_status="accepted"`，未审核或拒绝时直接拒绝关联）；② 声明的 `timebase_id` 必须在研究元数据时间基准表中已注册；③ 显式校准时钟同步抖动（`sync_error_ms`），超限（`sync_error_ms > max_allowed_sync_error_ms`）时拒绝关联；④ 严守负向科学红线：**代谢通量绝不是浓度**（Omics 反应通量试图声明为浓度或附带浓度量纲时直接触发 `ContractViolation` 拒算）。
- **声明式异构实验室表格映射（`ingest_mapping.yaml`）**：在 `ingestion/mapping.py` 中实现通过 YAML 配置映射异构湿实验导出表格（CSV/TSV/Parquet），实现列重命名、常量注入与枚举映射转换（如 `<LLOQ` / `BLQ` 自动映射为规范 `ObservationStatus.BLQ` 并抹除非实测数值），在零信息损失前提下将原始文件 SHA-256 摘要严格持久化至 `study.source_files` 确保证据链不可篡改，并提供 `PharmacologyStudy.from_mapping`。
- **离线结果包核验与差异对比工具链（`verify-bundle` & `diff`）**：CLI 新增 `verify-bundle` 与 `diff` 命令；`verify-bundle` 离线校验 `manifest.json` 与 `schemas/result_bundle.schema.json` 契约，重新逐一哈希全量落盘文件比对 SHA-256，排查文件篡改、文件丢失与未列盘多余文件；`diff` 命令对比两次分析运行结果包的元数据差异、文件增删改状态、Parquet 分析参数表数值变化（自动计算最大绝对/相对偏差并标注显著差异参数）与 JSON 诊断指标变动，支持 `--json` 格式化机器可读输出。
- **10 份落盘 JSON Schema**：在 `schemas/` 中导出并冻结第 10 份数据契约 `ingest_mapping.schema.json`。

## 已完成：Phase 4 高可行性切片（0.2.0）

- **探索性单次给药暴露区间**：用已经验收的一室静脉推注、恒速输注、血管外吸收和二室静脉推注解析解，在显式 `context_of_use` 下输出预测曲线、Cmax、Tmax、AUC∞、终末半衰期和可选的阈值以上时间。证据等级固定为 `predicted`。血管外参数保持 `CL/F` 与 `V/F`。独立对数正态扰动只产生分位带，并声明它不是置信区间或治疗窗。
- **进程外参考引擎**：`pharmacoweave-analytical` 以子进程和 JSON 交换运行同一模拟器，记录版本、MIT 许可证和请求哈希。`nlmixr2` 与 PK-Sim 只登记 copyleft 许可证，不导入、不启动。该版本还不接受参数相关，也不给出给药方案。调用方给出的对数参数相关见 0.2.2。

## 已完成：重复给药与稳态（0.2.1）

- **等剂量线性叠加**：重复静脉推注、恒速输注、血管外吸收和二室静脉推注。有限次数的 AUC∞ 是单次 AUC 乘以次数。
- **稳态闭式区间**：`auc_tau` 为 Dose/CL 或 Dose/(CL/F)。稳态不报告 AUC∞。时间限制在一个给药间隔内。输注时长不得长于给药间隔。
- 证据等级仍是 `predicted`。这不是给药方案。该版本的参数扰动仍然互相独立。对数相关见 0.2.2。

## 已完成：区间 NCA 与对数参数相关（0.2.2）

- **等剂量、等间隔 NCA**：`repeated_equal` 只报告最后一个闭合间隔的 `AUC_tau`、Cmax、Cmin、Cavg 和波动度，不把 Dose/AUC_tau 当作清除率。`steady_state` 由调用方声明后，清除率才是 Dose/AUC_tau（血管外为 Dose/(CL/F)）。两端缺定量点时不外推 `AUC_tau`。间隔内不报告 AUC∞。
- **调用方相关矩阵**：`parameter_correlation` 作用在对数参数尺度。不正定矩阵被拒绝。未提供相关时参数仍独立扰动。这不是群体模型。

## 已完成：一室恒速输注拟合（0.2.3）

- **一室恒速输注拟合**：复用 `iv_infusion_concentration`，估计 `CL` 与 `V`，并给出渐近标准误和 95% 置信区间。输注时长缺失、时长不短于观察窗、或曲率不足时诊断为失败，不输出清除率。无噪声回收的相对误差上限见 `docs/validation.md`。没有新的 ODE 求解器，结果也不标成 `CL/F`。

## 已完成：尿药排泄 NCA（0.2.4）

- **尿药排泄量与肾清除**：配置是 `analysis: urine_excretion`，不使用血浆梯形积分。区间排泄量是尿药浓度乘以记录体积。BLQ、超定量上限和缺失体积保持为空。区间重叠时拒绝。存在缺口或任一区间没有排泄量时，保留已算出的区间排泄量，总量和肾清除为空。肾清除只在区间连续且调用方提供同一受试者、同一分析物的血浆 AUC 时计算。结果在 `analysis/urine_excretion.parquet`，与血浆 `analysis/nca_parameters.parquet` 分开。

## 已完成：调用方进程外引擎槽（0.2.5）

- **调用方引擎槽**：`run_caller_engine` 只在可执行文件、版本字符串和许可证文本都存在时启动子进程。结果记录这三项，以及可执行文件、请求和响应的 SHA-256。缺任何一项则不创建子进程。子进程输出按原样保存，不解释成 PharmacoWeave 的估计，也不构成给药建议。
- **内置后端保持不变**：`supported_backends()` 只有 `pharmacoweave-analytical`。`nlmixr2` 与 PK-Sim 仍只登记许可证，不导入、不启动。包内不重写 NONMEM 或 PK-Sim。

## 已完成：0.2.6 至 0.2.10

- **0.2.6–0.2.7** 提供已有个体参数的两阶段对数汇总、调用方群体结果表、显式生理表、肝加单一组织的代数稳态及线性周转。0.2.7 加入逆方差加权汇总。
- **0.2.8–0.2.9** 提供恒定抑制周转、一室静脉推注驱动的效应室模拟、`accepted-record` 命令与结果包接线，以及三室静脉推注的闭式解和拟合。
- **0.2.10** 提供浓度驱动的产生项周转、三室单次解析暴露模拟和预测审计中的三室拟合选项。
- **0.2.10 后续收尾** 支持声明式浓度宽表导入、规范目录中的原始哈希透传，以及可独立复现的[氟氯西林公开基准](../examples/data/flucloxacillin_fasting/README.md)。

## 对照立项规划（0.2.10 基线）

立项原文在 `docs/development-plan.md`。可行性收窄在 `docs/feasibility.md`。和代码的对应关系如下。

| 规划 | 实现情况 |
|---|---|
| Phase 0–3：数据契约、NCA 与拟合、PD/DMPK/毒理证据、跨项目对齐 | 已完成。NCA 与拟合的范围大于第一刀，见上文 0.0.2 至 0.2.4。 |
| Phase 4 原文：PopPK、PBPK、QSP 引擎 | 已交付上文所列的有限模型、汇总和外部结果接线。进程内 NLME、全身动态 PBPK 与 QSP 网络仍拒绝。 |
| 收窄后的 Phase 4：0.2.0 至 0.2.5 的七项 | 已完成。内置可执行后端只有 `pharmacoweave-analytical`。 |
| 0.2.6 的五项有限函数 | 已完成：两阶段对数参数汇总、显式生理表、线性周转闭式解、肝加一个组织的稳态代数解、调用方群体结果表。 |
| 落盘契约 | 0.1.0 时 10 份。0.2.5 时 14 份。0.2.6 时 19 份。0.2.8 时 22 份。0.2.10 时 23 份，仍由 Pydantic 模型导出。暴露模拟与引擎交换契约保持 `0.2.2`。 |

## 当前发布基线（0.2.10）及后续候选改动

- `available`：`core`、`ingestion`、`bioanalysis`、`pk_nca`、`integrations`。
- `partial`：`pk_models`（一室静脉推注、一室恒速输注、一室血管外吸收、二室静脉推注、三室静脉推注）、`diagnostics`（SVG 图形与先验预测校准审计）、`reporting`、`pd_models`（原始尺度直接与 Sigmoid Emax、效应室闭式解、研究观测桥接）、`pkpd`、`dmpk`（体外记录、蛋白结合与显式假设 IVIVE）、`toxicology`（毒理终点记录与研究观测桥接）、`simulation`（单次、等剂量等间隔重复和声明稳态解析暴露，三室仅限单次）、`population_pk`（已有个体估计的加权与不加权两阶段汇总、调用方结果表）、`pbpk`（调用方生理表、肝加一个组织的代数稳态）、`qsp`（线性、恒定抑制与浓度驱动产生项周转）。
- **0.2.11 候选**：`destructive-nca` 支持单次给药、每个体在指定基质仅一个时点的独立破坏性采样队列。计算有限窗口均值 AUC、标准误和有效样本量，参见[配置和示例](data-contracts.md#破坏性采样-nca)。
- **Unreleased 科学增量（见[数据契约](data-contracts.md#显式不规则给药模拟scheduleexposureresult)）**：
  - `pharmacoweave.simulation.simulate_explicit_dosing_schedule` 支持有限条不规则剂量/间隔/输注时长的 1c/2c/3c 解析叠加、精确 `Cmax`/`Tmax` 与超阈值时长、研究受试者剂量提取，接入 CLI `simulate`、ResultBundle 与 `schemas/schedule_exposure.schema.json`。
  - `pharmacoweave.pd_models.fit_effect_compartment` / `fit_study_effect_compartment` 与 `pharmacoweave.pkpd.fit_linked_effect_compartment` 支持固定 `E0`/`Hill` 与一室静脉推注 PK 下联合估计 `ke0`/`Emax`/`EC50`，提供拟合诊断、原生 SVG 与证据导出，接入 CLI `effect-fit`、ResultBundle 与 `schemas/effect_compartment_fit.schema.json`。纯滞后和间接反应拟合需要各自的独立基准。
- 当前仍显式拒绝：同一个体跨时点重复的稀疏 NCA、不等剂量或不等间隔的重复给药、间接反应参数估计、效应滞后拟合、隐式物种生理查找表、非显式假设体内外推、SEND 导出、临床给药建议、群体后验、全身动态 PBPK 和 QSP 网络。`population_pk`、`pbpk`、`qsp` 的 `run_in_process` 继续拒绝。

## 药效评价与交接的后续验收

2026-12-10 工作区已交付原生化合物审查归档接收、按药物盘点效应和毒理终点、可核验报告及只读 stdio MCP。优先补足能改变药效解释的研究资料和统计方法。[当前实现与运行示例](interoperability.md)

| 优先级 | 交付物和前提 | 可核验的验收条件 |
|---|---|---|
| P1　主要终点与对照 | 在已授权研究中登记预先指定的终点、分析单位、基线、观察窗、对照给药、比较角色和重复结构。先支持一种有独立参考的设计。 | 区分有记录、可定量和进入比较的个体数。配对、时间错位、技术重复、未给药对照和缺测都有用例。分组效应量及区间与独立计算一致；设计不足时输出原因。 |
| P2　正式药物与结果回流 | 两端确认研究用最小契约。补充受试物批次/制剂、干预模态、审查的计划 ID 与版本、主要终点判据及获准共享的数据范围。 | 双方各自的生产者和接收者往返一份授权研究。相同摘要重复接收可识别；旧计划、错误受试物或不匹配时间窗均被发现。接收记录链接本地 manifest、效应量、不确定性、审核人及判断理由。 |
| P3　扩展代理查询 | 真实协作需要跨多个报告时，再增加按授权清单限定的目录、摘要和视图，另行评估远程传输。 | CLI 与 MCP 对同一快照返回相同的状态、来源和数值；越范围读取被拒绝。启动分析或写回研究计划应有独立的调用协议。 |

靶点排序、分子生成和结构优化留在 TheraWeave 及其外部工具。本项目后续的模型扩展以已登记终点、适用实验和独立参考为前提。

P1 的两平行组连续终点已通过公开动物研究及独立重算。当前工作区也可从原始孔拟合体外效力、在本地并排查看多个结果包、导入 QikProp CSV。跨项目正式结果回流及多研究远程查询仍按上表单独验收。[实验药理实施记录](experimental-pharmacology-and-schrodinger-roadmap.md#2026-12-10-实施复核)

## 计划：0.2.10 之后

[后续实施计划](next-steps-after-0.2.10.md)记录独立破坏性采样 NCA 的交付范围，以及不等间隔解析暴露、效应室拟合和外部引擎接线的前置条件。新功能按独立数值参考、失败用例和契约兼容检查验收。

**仍不排进实现顺序**

- 临床给药建议、隐式物种生理表、SEND 符合性与 21 CFR Part 11。
- 把 `parameter_correlation` 解释成群体清除率或 NLME 后验。

## 持续约束

- 新算法先有基准和失败用例，再出现在公开函数里。
- 负结果、删失、排除原因和局限性留在输出里。
- 人类临床数据保持研究用标识，例子里不放可识别的受试者信息。
- 跨项目协作保持文件级交换，零运行时耦合；预测与实测、静脉参数与表观参数保持类型隔离。
