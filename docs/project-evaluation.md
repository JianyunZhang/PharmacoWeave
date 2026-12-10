# PharmacoWeave 项目设计评估与下一阶段实施方案

> **文档版本**　v3.12<br>
> **更新日期**　2026-12-10<br>
> **适用范围**　0.2.10 发布基线及当前工作区。下文带版本号的对照表保留历史口径。<br>
> **演进记录**：v1.0 基于 `0.0.1`；v2.x 记录至 `0.0.7`；v3.0 记录 `0.1.0`；v3.1–v3.3 记录 `0.2.0`–`0.2.2` 的功能落地；v3.4 记入 0.2.3 的一室恒速输注拟合；v3.5 记入 0.2.4 的尿药排泄 NCA；v3.6 记入 0.2.5 的调用方进程外引擎槽；v3.7 把立项 Phase 0–4 与已落地代码对照到 0.2.5；v3.8 指向群体模型、PBPK 与 QSP 的分期计划；v3.9–v3.10 记录 0.2.6 的有限函数及后续顺序。v3.11 更新至 0.2.10，补充宽表导入与公开基准。

---

## 一、 评估概述与核心结论

### 2026-12-10 对照 OmicsWeave 的设计判断

**保留独立药理研究模型、文件契约和证据分级，优先补足已有药物的终点评价。** OmicsWeave 的契约优先、分析层独立、可追溯结果包适合沿用。药物评价还需要实际受试物、剂量、途径、受试者、样本、给药时钟和检测上下限，直接套用组学差异表会丢失这些信息。TheraWeave 负责审查干预假设、工具和风险。两端共享药物身份和证据引用，PharmacoWeave 对本研究的测量和估计负责。[OmicsWeave 架构 §§5–8](../../OmicsWeave/docs/omicsweave_arch_design_v2.md) · [双项目总纲 §§1、3、5、7](../../OmicsWeave/docs/omicsweave_theraweave_development_plan.md)

| 研究工作 | 当前可调用的实现与证据 | 可支持的判断及限制 |
|---|---|---|
| 登记与质控 | CSV/TSV/Parquet、宽表映射、单位与分子量、实际剂量、时间基准、BLQ、平行样及来源摘要 | 可以核查某次给药后具体测了什么。技术重复可以登记，不能增加独立个体数。[研究模型](../src/pharmacoweave/core/study.py) |
| 已有药效和毒理终点 | `assess-endpoints` 按实际给药选药，分别统计效应和毒理记录与个体数，保留取样时钟、检测方法、检测 QC、原始状态和排除原因。Python 桥接另支持直接、区间和事件时间效应 | 有数值零、缺测和完全没有该类记录可分别回查。未登记分级或死亡计数时，相应毒理模型要求补充记录。这里提供描述性结果。[终点报告](../src/pharmacoweave/integrations/endpoint_assessment.py) · [观测桥接](../src/pharmacoweave/core/observation_bridge.py) |
| 暴露与剂量解释 | 血浆 NCA、尿排泄、已声明稳态的区间 NCA、一至三室的限定模型。工作区含单剂量独立破坏性队列的有限窗口 AUC 与 SE | 能区分 CL 与 CL/F、连续采血与破坏性采样。公开氟氯西林数据核对的是逐人 PK 指标，不能据此评价 PD 模型的实际预测性能。[公开基准及独立参考](../examples/data/flucloxacillin_fasting/README.md) |
| 暴露–效应 | `emax` 用明确的浓度与同一终点、基质和方法的效应配对。`effect-fit` 在固定 E0、Hill 和一室静脉推注 PK 时估计 ke0、Emax、EC50。 | 参数、诊断、预测和遗漏记录分别解释。合成曲线验证数值恢复，真实研究中的可辨识性和对照效果需逐项验证。[直接效应](../src/pharmacoweave/pkpd/link.py) · [效应室回归](../tests/regression/test_effect_compartment_fit.py) |
| DMPK、毒理与扩展模型 | 体外 ADME/蛋白结合、显式假设的 IVIVE、预测偏差审计、毒理记录；解析给药模拟、两阶段参数汇总、单组织稳态及有限周转模型 | 体外活性、体内估计和模拟轨迹各有证据等级。群体后验、全身动态 PBPK、QSP 网络仍属远期范围。[可执行模块清单](../src/pharmacoweave/core/roadmap.py) |
| 交付与 AI 调用 | 结果包带 SHA-256、HTML、核验和差异比较。已实现 TheraWeave 化合物审查归档接收、JSON CLI 和指定快照的只读 stdio MCP | 可核对“哪一批上游记录连接到哪一个受试物、有哪些本地读数”。正式验证计划的跨仓库回写、真实课题科学验收仍待完成。[实际契约与调用](interoperability.md) |

**优先修订的三处设计**

1. **把主要终点与比较设计放在新模型之前。** OmicsWeave 有样本、因素和比较角色。PharmacoWeave 已有 `group_id`、时钟和剂量，尚缺可执行的预设终点与对照比较契约。下一步应固定指标、基线、方向、对照、时间窗、实验单位和重复结构，并同时报告效应量、区间及缺测。组学通量、组间方向相反和跨组学收敛仅随原来源引用。
2. **把上游药物的身份和来源落实到字节级。** 早期示意的 `CandidateCompound` 不是 TheraWeave 当前写出的文件。接收器现按其已完成的 `compound-review` 0.1 归档读取，审核过的体外 IC50、预测性质、外部物种以及本地受试物各有字段。若更换盐型、制剂或批次，需研究负责人核对实际受试物及映射。
3. **区分数据交付与研究反馈。** CLI 形成可复核快照，MCP 查询经选择的快照。PharmacoWeave 可导出 estimated 参数和 predicted 曲线。正式反馈还需要 TheraWeave 端按计划 ID、版本和预设判据接收，记录支持、未支持或不确定及理由。当前显式 JSON 拟合请求与用于打包的研究目录可分别提供，研究者仍需核实它们的观测来源。[验收安排](roadmap.md#药效评价与交接的后续验收)

PharmacoWeave 定位为**面向定量药理学研究的数据模型与验证工具包（Research-use Quantitative Pharmacology Toolkit）**，旨在解决定量药理学实验数据孤岛、跨项目证据边界混乱、单位量纲失真、BLQ（低于定量限）处理不规范以及缺乏可复现审计追踪等核心痛点。

### 综合评估结论（0.2.10 基线）

1. **设计边界仍然成立**  
   Research Use Only、封闭单位、`CL` 与 `CL/F` 隔离、BLQ 原值保存、预测与实测分层继续约束后续实现。领域类型可独立使用，校验和结果包写出层仍有跨模块编排依赖。[实际依赖方向](architecture.md#依赖方向)
2. **立项 Phase 0–3 可运行，Phase 4 已交付有限模型和结果接线**

   当前覆盖研究契约、宽表映射、公开人体 NCA 基准、单次与等剂量间隔 NCA、尿药排泄、房室与 Emax 拟合、显式假设 IVIVE、预测审计、跨尺度对齐和结果包核验。Phase 4 包含解析暴露、进程外引擎槽、加权及不加权两阶段汇总、显式生理表、单组织代数稳态、效应室和三种闭式周转。已验收记录可由 `accepted-record` 接入结果包。0.2.10 有 23 份契约，破坏性采样 NCA 候选新增两份。
3. **原 Phase 4 的重型引擎没有打开**  
   立项里的群体后验、全身动态 PBPK 和 QSP 网络仍然拒绝。内置可执行后端只有 MIT 解析参考引擎。调用方引擎槽只在可执行文件、版本和许可证文本都存在时启动，不把 nlmixr2 或 PK-Sim 写进依赖。临床给药建议和隐式生理表继续拒绝。

---

## 二、 设计的合理性评估

```mermaid
flowchart TB
    subgraph Ecosystem ["Weave 跨项目生态协同（文件级交换，零运行时耦合）"]
        OW["OmicsWeave<br/>(组学机制 / 代谢通量)"]
        TW["TheraWeave<br/>(候选靶点 / predicted ADMET / 先验审计)"]
        EW["EphysWeave<br/>(电生理表型 / sync_error_ms)"]
        PW["PharmacoWeave 0.2.10<br/>(宽表导入 / NCA / PK 与 PD / 预测审计 / 结果包)"]
    end

    OW -->|"通量与生物证据 (禁标为浓度)"| PW
    TW -->|"预测性质与候选物 (保持 predicted)"| PW
    EW -->|"带时钟同步误差的神经终点"| PW
    PW -->|"带 derived_from 的 PharmacologyEvidence"| TW

    subgraph InternalArch ["PharmacoWeave 内部 Hub-and-Spoke 架构"]
        direction TB
        Ingestion["ingestion / bioanalysis<br/>(长表与宽表映射 / SHA-256 / 派生观测表)"] --> Core["core 领域核心<br/>(实体 / 封闭单位 / 观测桥接 / 平行样聚合 / Bundle 核验与 Diff)"]
        PK["pk_nca / pk_models<br/>(血浆与尿药 NCA / 1c IV·输注·EV / 2c IV / 3c IV)"] --> Core
        PD["pd_models / pkpd<br/>(直接与 Sigmoid Emax / 显式浓度配对 / 效应室)"] --> Core
        DMPKTox["dmpk / toxicology<br/>(体外 ADME / 蛋白结合 / 探索性 IVIVE / 毒理终点)"] --> Core
        DiagRep["diagnostics / reporting / integrations<br/>(局限性门禁 / 原生 SVG / 预测审计 / 跨尺度对齐守卫)"] --> Core
        Phase4["population_pk / pbpk / qsp<br/>(加权两阶段 / 生理表与单组织稳态 / 闭式周转)"] --> Core
    end
```

### 2.1 `0.1.0` 已闭环的关键里程碑能力
1. **研究目录观测向药效与毒理终点的显式桥接**：打通研究表 `observations`（`effect`、`toxicity`）向 `EffectObservation` 与 `ToxEndpoint` 的转换（`study.bridge_effects` 与 `bridge_toxicology`），自动解析关联给药事件、时间差、生物基质与量纲，附加强制性研究用局限性声明。
2. **跨尺度电生理与组学对齐及全链条可追溯性**：交付 `dose_event → in vivo exposure → EphysWeave / OmicsWeave PD endpoint → source artifact` 端到端示范流；强制校验受试者标识审核通过状态（`review_status="accepted"`）、显式注册时钟及同步抖动阈值（`sync_error_ms`）；严守“代谢通量绝不是浓度”科学红线。
3. **声明式原始异构表映射与哈希不可篡改性**：支持通过 `ingest_mapping.yaml` 映射异构湿实验导出表格（CSV/TSV/Parquet），实现列重命名、常量注入与枚举映射转换（如 `<LLOQ` / `BLQ`），将原始文件 SHA-256 摘要严格持久化至 `study.source_files`。
4. **离线结果包核验与差异对比工具链**：提供 `pharmacoweave verify-bundle`（离线逐一哈希全量落盘文件比对校验和、排查文件篡改与未列盘文件）与 `pharmacoweave diff`（对比两次分析运行的元数据差异、文件树增删改状态、Parquet 分析参数表数值相对误差与 JSON 指标变动）。
5. **全链路 CLI 与当时的 10 份 JSON Schema**：0.1.0 导出并冻结 `schemas/ingest_mapping.schema.json`，使当时的契约达到 10 份；CLI 支持 `verify-bundle`、`diff`、`ingest` 子命令；提供完整运行演示 `examples/multiscale_ephys_omics_alignment.py` 与 `examples/ingest_mapping_demo.py`。0.2.x 又增加暴露模拟、引擎交换、尿药配置和调用方引擎槽，截至 0.2.5 共 14 份。0.2.6 再增加五项结果契约，共 19 份。0.2.8 再增加周转抑制、效应室和三室回收，共 22 份。0.2.10 再增加浓度驱动周转，共 23 份。暴露模拟与引擎交换契约保持 `0.2.2`。

### 2.2 `0.2.10` 已实现、部分实现与仍拒绝的功能

**可执行**

- 研究实体、封闭单位、显式分子量换算、BLQ 与平行样、声明式 `ingest_mapping.yaml`、结果包、`verify-bundle` 与 `diff`。
- 单次连续采血 NCA：静脉推注、恒速输注、口服、皮下、肌注。等剂量且等间隔时，`repeated_equal` 报告区间 `AUC_tau`；`steady_state` 由调用方声明后，清除率才是 Dose/AUC_tau，血管外为 Dose/(CL/F)。
- 尿药排泄：单独配置。排泄量是浓度乘以记录体积。BLQ 与缺失体积保持为空。肾清除使用调用方给出的血浆 AUC，并与血浆清除率分开存放。
- 拟合：一室静脉推注、一室恒速输注（`CL`、`V`）、一室血管外、二室与三室静脉推注，以及直接效应和 Sigmoid Emax，含适用的渐近标准误与 95% 置信区间。输注时长缺失、时长不短于观察窗或不可辨识时不输出清除率。
- 显式生理假设的 Well-Stirred IVIVE，以及预测对体内估算的折叠误差审计。
- 解析模拟覆盖单次、等剂量等间隔重复和稳态，三室静脉推注仅支持单次。可选 `parameter_correlation` 在对数参数尺度上应用。内置可执行后端是 MIT 的 `pharmacoweave-analytical`。调用方另给可执行文件、版本和许可证文本时，可以单独启动该文件并记录哈希。
- 有限模型包括加权与不加权两阶段对数汇总、生理表校验、肝加一个组织的代数稳态，以及线性、恒定抑制与浓度驱动产生项周转。效应室和周转的模拟输出保持 `predicted`。
- 公开氟氯西林示例以发表的空腹总血浆浓度核验逐人 NCA、宽表映射、规范研究目录往返和原始 CSV 哈希。可通过 [Notebook](../examples/flucloxacillin_fasting_nca.ipynb) 或 [CLI](../examples/data/flucloxacillin_fasting/README.md#本地复现) 复现。

**只覆盖已写明的模型**

- 效应室使用给定的 `ke0` 模拟。效应滞后和间接反应参数估计仍待独立基准。IVIVE 使用显式生理假设，结果保留预测等级。报告采用 HTML 和 SVG。

**继续拒绝**

- 同一个体跨时点重复的稀疏采样、剂量或间隔不相等的重复给药。
- 进程内群体后验、全身动态 PBPK、QSP 网络，以及把 nlmixr2 或 PK-Sim 引进 import 图。`run_in_process` 继续拒绝这三项。
- 临床给药建议、SEND 符合性声明、21 CFR Part 11。

---

## 三、 立项阶段与 0.2.10 代码的对照

| 立项阶段 | 原规划要交付的内容 | 0.2.10 基线及收尾改动 |
|---|---|---|
| Phase 0 | 可安装包、示例研究、Schema 与许可证 | 已完成（0.0.1）。包名是 PharmacoWeave。 |
| Phase 1 | 导入、BLQ、NCA、基础拟合、诊断、报告和结果包 | 宽表浓度导入及公开基准，单次与等剂量间隔 NCA，尿药排泄，一室静脉推注、输注、血管外及二室、三室静脉推注拟合。 |
| Phase 2 | 暴露–效应、体外 ADME、毒理记录和证据回传 | 已完成直接效应与 Sigmoid Emax、体外 ADME、显式假设 IVIVE、毒理终点和预测审计。间接反应没有做。 |
| Phase 3 | 组学与电生理终点对齐，能追溯到源文件 | 已完成对齐、声明式映射、`verify-bundle` 与 `diff`。代谢通量不能标成浓度。 |
| Phase 4 原意 | 接入经过验证的 PopPK、PBPK、QSP 引擎 | 已交付有限模型、两阶段汇总与调用方结果表。nlmixr2 与 PK-Sim 只登记许可证。 |
| Phase 4 收窄后的顺序 | 解析暴露、重复与稳态、间隔 NCA、对数相关、输注拟合、尿药 NCA、调用方引擎槽 | 已完成，对应 0.2.0 至 0.2.5。调用方引擎槽不解释子进程输出，也不构成给药建议。 |

## 四、 当前边界与后续实施

```mermaid
flowchart LR
    Done["0.2.10 已交付<br/>解析模型与已验收记录接线"] --> Held["当前边界<br/>群体后验 / 全身动态 PBPK / QSP 网络 / 临床给药"]
```

上表里收窄后的 Phase 4 和 0.2.6 的五项有限函数已经完成。调用方引擎槽只在可执行文件、版本和许可证文本都存在时启动子进程，并记录文件哈希；缺任何一项则零子进程。MIT 参考引擎仍可运行。nlmixr2 与 PK-Sim 不进入依赖，包内也不重写 NONMEM 或 PK-Sim。细则见 `docs/validation.md`。

| 状态 | 目标 | 实现细则 | 验收 | 明确不做 |
|---|---|---|---|---|
| 维持拒绝 | 群体后验、全身动态 PBPK、QSP 网络、间接反应、效应滞后、不等剂量方案、临床给药 | 三个模块的 `run_in_process` 继续拒绝。新算法没有冻结参考就不得出现在公开函数里。 | 现有拒绝测试保持失败。 | 不把对数相关矩阵或两阶段几何均值解释成群体清除率。 |

0.2.11 候选通过独立的 `destructive-nca` 配置和结果契约交付单次给药破坏性队列的有限窗口 AUC。后续工作区增加显式不规则给药的解析叠加模拟，以及固定 E0、Hill 和一室静脉推注 PK 时对 ke0、Emax、EC50 的联合估计。加上本次单药终点报告，当前共导出 28 份 JSON Schema。纯时间滞后 `fit_effect_lag()` 与间接反应 `fit_indirect_response()` 仍待专属基准。

当前优先级见[药效评价与交接的后续验收](roadmap.md#药效评价与交接的后续验收)。其他候选模型及前置条件见[0.2.10 之后的实施计划](next-steps-after-0.2.10.md)。
