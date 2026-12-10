# 0.2.10 之后的项目评估、未完事项与进一步实施计划

> **文档版本**：v1.1<br>
> **更新日期**：2026-11-13<br>
> **适用基线**：PharmacoWeave `0.2.10`（commit `d6114c2`）及后续宽表导入与公开基准收尾改动<br>
> **关联文档**：`docs/roadmap.md`、`docs/project-evaluation.md`、`docs/phase4-population-pbpk-qsp.md`、`docs/next-steps-after-0.2.6.md`、`docs/workflow-and-ecosystem-strategy.md`、`docs/validation.md`

本文基于 `0.2.10` 代码库及工作区现状，对已经落地的能力、当前仍处于拒绝或预留状态的未完事项、工程与文档层面需要立即收口的瑕疵，以及推进下一阶段实现所需的具体前置步骤进行系统梳理。

---

## 一、 现阶段实施情况评估

### 1.1 工程规模与依赖卫生

- **契约与回归**　0.2.10 基线有 23 份 JSON Schema。独立破坏性采样 NCA 增至 25 份，显式给药序列和效应室拟合增至 27 份。2026-12-10 的工作区加入单药终点报告后共 28 份。[契约清单](../src/pharmacoweave/schema_export.py)
- **核心依赖极简**：`pyproject.toml` 仅声明 `pandas`、`pyarrow`、`pydantic`、`jinja2`、`PyYAML` 和 `jsonschema`；数值算法（NCA 积分、阻尼 Levenberg–Marquardt、矩阵求逆、Cholesky 分解、正态/t 分位、Well-Stirred IVIVE 与误差审计）及 SVG 诊断图全部由标准库纯 Python 实现，未引入 `scipy`、`matplotlib` 或任何 copyleft 外部包（`nlmixr2`、`PK-Sim`、`MoBi`、`NONMEM` 均未进入运行时 `import` 图）。
- **持续集成配置**：`.github/workflows/ci.yml` 在 Python 3.11 与 3.12 上运行 `ruff check src tests examples`、`mypy src/pharmacoweave` 与 `pytest`。

### 1.2 架构合理性与认识论边界

1. **领域类型与运行编排**　分析模块使用 `core` 的研究实体、单位和模型记录。`core.validation` 复用证据守卫，`core.bundle` 依赖表格写出与报告模块。后续药效评价优先级及实际依赖见[设计评估](project-evaluation.md)和[架构](architecture.md#依赖方向)。
2. **科学护栏硬化进类型与 Schema**：`research_use_only` 强制标记、封闭单位词表（区分 `mg` 与 `mg/kg`、禁止无分子量前提下自动互转质量与摩尔）、`CL`/`Vz` 与 `CL/F`/`Vz/F` 严格隔离、BLQ 不可变且禁填 `0`、以及 5 级跨项目 `evidence_type`（`observed`/`estimated`/`predicted`/`literature`/`hypothesis`）防越权守卫均已全链条生效。
3. **Phase 4 采用理性收敛策略**：在未引入外部大型求解器冻结基准前，没有在库内强行重写 NLME 或全身动态 PBPK，而是按“Benchmark-First（先冻结独立参考与失败用例，再进入公开函数）”的原则，通过 `0.2.0`–`0.2.10` 分 slice 落地了可独立核验的解析模拟、重复给药/稳态 NCA、尿药排泄、二/三室拟合、进程外参考引擎与有限规模两阶段/生理表/周转闭式函数。

### 1.3 宽表导入与公开基准收尾

- `WideConcentrationMapping` 支持声明固定和逐行采样时点。`raw_source_files.json` 将原始输入哈希随规范研究目录带入结果包。
- [氟氯西林公开基准](../examples/data/flucloxacillin_fasting/README.md) 提供 CLI 和[可运行 Notebook](../examples/flucloxacillin_fasting_nca.ipynb)，逐人核对独立 NCA 参考并验证结果包。
- 路线、评估、可行性和架构说明已对齐 0.2.10。三室静脉推注报告显示专用横幅。

---

## 二、 已经完成的事项与未完事项

### 2.1 按模块执行状态统计（0.2.10 基线及宽表扩展）

依据 `src/pharmacoweave/core/roadmap.py`：

| 状态 | 模块 | 已交付的核心能力 | 明确边界 / 仍拒绝部分 |
|---|---|---|---|
| `available` | `core` | 研究实体、封闭单位与显式分子量换算、平行样聚合 `collapse_replicates`、严格关系校验、研究观测向 PD/毒理桥接（`bridge_effects`/`bridge_toxicology`）、不可变结果包导出、`verify-bundle` 离线 SHA-256 核验、`diff` 差异对比 | 无内部隐式单位换算；不覆盖既有结果包目录 |
| `available` | `ingestion` | CSV/TSV/Parquet 研究目录读写、`ingest_mapping.yaml` 声明式异构表映射、`wide_concentration` 宽表展开、`status_tokens` 及 `raw_source_files.json` 哈希透传 | 通过配置显式映射列 |
| `available` | `bioanalysis` | 不修改原始观测的可审计 BLQ 策略与 `derived_observations.parquet` | 禁止用 `0` 静默替换 BLQ |
| `available` | `pk_nca` | 单次连续采血、等剂量等间隔及声明稳态区间 NCA、尿药排泄；0.2.11 候选交付单次给药独立破坏性队列的有限窗口 AUC 与 SE | 同一个体跨时点重复的稀疏设计及不等剂量或不等间隔的重复给药仍拒绝 |
| `available` | `integrations` | 5 级证据防篡改守卫（`screen_exchange`）、跨项目 `PharmacologyEvidence` 往返、Ephys/Omics 跨尺度时序对齐（`review_status="accepted"` + `timebase_id` + `sync_error_ms` + 禁通量标成浓度）、MIT 参考后端 `pharmacoweave-analytical`、`engine-slot` 调用方可执行文件槽 | 不导入其他 Weave 包；`nlmixr2`/`pk-sim` 在 `run_backend` 中直接拒绝；`engine-slot` 响应原文保存不解释 |
| `partial` | `pk_models` | 1 室 IV 推注（OLS & WNLS）、1 室恒速输注（`CL`/`V`）、1 室血管外（`ka`/`CL/F`/`V/F`）、2 室 IV 推注（`CL`/`V1`/`Q`/`V2`）、3 室 IV 推注闭式解、无噪声回收与研究拟合（`CL`/`V1`/`Q2`/`V2`/`Q3`/`V3`），均带渐近 SE 与 95% CI | 仅限上述 5 类结构与连续采样单剂量曲线；不提供多次给药拟合或 ODE 通用拟合器 |
| `partial` | `pd_models` & `pkpd` | 原始效应尺度直接/Sigmoid Emax 非线性最小二乘与 SE/CI；显式浓度配对检查；1 室 IV 推注驱动效应室闭式解（`simulate_effect_compartment`，`predicted` 等级） | 拒绝用 AUC/Cmax 充当直接效应浓度；拒绝估计效应滞后（`ke0`）与间接反应参数（`fit_effect_lag`/`fit_indirect_response`） |
| `partial` | `dmpk` & `toxicology` | 体外通透性、微粒体/肝细胞 CLint、`fu_plasma`/`fu_mic`/`blood_to_plasma_ratio`；显式生理假设 Well-Stirred 探索性 IVIVE（严格 `predicted`）；研究级毒理终点与桥接 | 拒绝隐式物种生理表；拒绝由 IVIVE 推导人体起始剂量；不作 SEND 导出 |
| `partial` | `diagnostics` & `reporting` | Pass 必须携带局限性校验；先验预测 vs 体内实测双向折叠误差审计（AFE/AAFE/2x/3x、`audit-predictions`）；Jinja2 HTML 报告与 6 类原生 SVG | 仅 HTML + SVG，未实现 PDF 输出与监管级统计申报包 |
| `partial` | `simulation` | 单次、等剂量线性叠加重复给药及稳态解析暴露（1c IV/输注/EV、2c IV；3c IV 仅单次），可选对数参数 Cholesky 相关分位带 | 拒绝 3c IV 重复给药/稳态；拒绝不等剂量/不等间隔；不代表群体后验或治疗窗 |
| `partial` | `population_pk` | 已有个体估计的不加权与按标准误逆方差加权两阶段对数汇总；无子进程调用方群体结果表核验器（`load_population_result_table`） | `run_in_process` 拒绝 FOCE/Laplace/SAEM/MCMC 与群体后验估计 |
| `partial` | `pbpk` | 显式生理表校验（`validate_physiology_table`，流量守恒容差 rel 1e-6 / abs 1e-9）与肝+单一组织稳态代数解（`steady_state_one_tissue`） | `run_in_process` 拒绝动态全身多器官 PBPK、时间过程求解与物种默认表 |
| `partial` | `qsp` | 线性周转、恒定抑制周转（`I in [0, 1)`）及 1 室 IV 浓度驱动产生项周转的闭式解；通用入口 `pharmacoweave accepted-record` | `run_in_process` 拒绝多状态、反馈、时滞、SBML 网络及浓度调制清除（`kout * C`） |

### 2.2 仍未完成的事项汇总

1. **中期算法与外部引擎适配缺口（当前显式拒算领域）**：
   - **PopPK 进程外专用适配器**：`engine-slot` 当前仅传递未解析原始文本与 SHA-256；尚未建立面向 **`nlmixr2`（R 脚本子进程）** 的输入数据集生成、控制脚本模板、随机效应/残差/诊断表结构化解析及容器化契约适配器。
   - **PBPK 进程外专用适配器**：尚未建立面向 **`PK-Sim CLI` / `ospsuite`** 的配置转换、组织浓度轨迹回收与 `predicted` 级别封装。
   - **动态 PK/PD 参数反演估计**：已知或联立 PK 驱动下的 **效应室（`ke0`）拟合** 与 **间接反应模型（I–IV 型 turnover 参数反演）**。
   - **复杂试验设计覆盖**：同一个体跨时点重复的稀疏设计需要带协方差的估计。不等剂量和不等间隔叠加模拟、实测区间 NCA 及多基质研究模板仍待独立基准。
2. **生态整合与工程底座扩展（中远期规划，`docs/workflow-and-ecosystem-strategy.md` 第 4 节）**：
   - **跨批次 Parquet + DuckDB 联邦查询库**：跨多个历史 `ResultBundle` 的靶点/化合物纵向检索视图。
   - **领域格式与商业前端互操作**：可选扩展 **RDKit**（SMILES/精确分子量校验）、**NWB / AnnData** 标准直连元数据导入、**SDGR（Maestro / QikProp / LiveDesign）** CADD 预测表自动降级导入适配器、以及系列化教学 Notebook（规划 `01`/`02`/`03`）。
   - **报告扩展**：可选 PDF 报告渲染（纯展示导出）。
3. **保持永久拒绝（除非项目定位重构否则不纳入实施）**：
   - 自动推导临床给药方案或首次人体起始剂量；内置隐式物种生理查找表；把相关矩阵或两阶段几何均值标为实测/群体清除率；在 Python 运行时引入 copyleft 引擎包；CDISC SEND 正式申报导出与 21 CFR Part 11 合规性声明。

---

## 三、 接下来需要哪些步骤具备进一步实施条件

遵循本项目一贯的工程与科学纪律，后续任何新功能开发均应依次满足以下 **四个阶段的前提条件**：

```mermaid
flowchart LR
    S1["Step 1 环境与基线复验"] --> S2["Step 2 宽表与公开基准收尾"]
    S2 --> S3["Step 3 选定主线并冻结参考基准"]
    S3 --> S4["Step 4 契约与 CI 分层准入"]
```

### Step 1：恢复可复现开发与验证环境（工程硬前提）

在 Python 3.11 与 3.12 环境安装 `pip install -e ".[dev]"`，复验 `ruff check src tests examples`、`mypy src/pharmacoweave` 和全量 `pytest`。Schema 一致性由测试校验，`python -m pharmacoweave.schema_export` 用于更新已生成文件。Notebook 内核依赖见[基准说明](../examples/data/flucloxacillin_fasting/README.md#notebook)。

### Step 2：宽表与公开基准收尾

验收覆盖宽表输入、规范 CSV、TSV 和 Parquet 目录往返、逐人 NCA 对照、原始 CSV 哈希透传、Notebook 从干净内核运行和三室报告横幅。收尾改动记录在 `CHANGELOG.md` 的 Unreleased 条目中。验证环境及示例的生成产物写入 Git 忽略的 `results/`。

### Step 3：锁定下一阶段聚焦主线并备齐“Benchmark-First”准入件

**同一里程碑内应只推进一条科学主线，禁止无冻结基准的代码先入库。** 建议评估研究需求后，在以下三条备选路线中择一启动，并按要求先行准备对应的前置资产：

#### 备选路线 A：深化核心药理建模与实验覆盖（纯 Python、零外部许可证门槛）
* **目标切片（建议顺序 `0.2.11` / `0.2.12`）**：
  1. **破坏性采样 NCA**：0.2.11 候选已支持单次给药独立队列。对声明的名义时点计算均值曲线的有限窗口 AUC、Bailer 标准误和 Satterthwaite 自由度，使用独立配置与结果契约。
  2. **效应室 $k_{e0}$ 与基础间接反应模型参数反演拟合**：在已知/固定 PK 参数或明确实测浓度曲线驱动下，为 `pd_models` / `pkpd` 补齐带阻尼非线性估计与 SE/CI，直接服务 `EphysWeave`/`OmicsWeave` 药效时间滞后建模。
  3. **不等剂量与不等给药间隔的线性叠加模拟/区间 NCA**：突破当前仅支持等剂量等间隔的限制，引入按 `DoseEvent` 序列精确累加的线性叠加。
* **动工前必须具备的条件**：
  * 先在仓库外用 50 位 `Decimal` / `SciPy` / `PKNCA` 独立计算并冻结 `tests/regression/*.json` 真值参考文件；
  * 预先定义清晰的失败用例矩阵（如采样时间跨度覆盖不足导致的 $k_{e0}$ 不可辨识、稀疏设计单时间点有效个体数 $< 2$、或自由度不足时不输出 SE/CI）。

#### 备选路线 B：打通 Phase 4 结构化外部重型引擎适配器（突破 PopPK / PBPK 仅读表状态）
* **目标切片（推进至 `0.3.0` 真实集成）**：
  1. **结构化 `nlmixr2` 子进程适配器**：基于现有 `engine-slot`（`0.2.5`）的许可证与哈希协议和 `population_result_table`（`0.2.6`）的产物校验器，新增独立模块将 `PharmacologyStudy` 导出为标准化非临床研究数据集（保持研究标识、零 PHI）及声明式模型脚本描述，在进程外调用环境内的 `Rscript` 运行 `nlmixr2`，回收集体固定/随机效应参数、协变量效应、诊断残差，并以 `estimated` 级别回流封装进 `ResultBundle`。
  2. **结构化 `PK-Sim / MoBi` 适配器雏形**：针对体外 DMPK + 显式生理参数表，生成进程外文件交换包并解析组织预测轨迹（严格保持 `predicted`）。
* **动工前必须具备的条件**：
  * **外部执行沙盒准备**：在本机或独立 Dockerfile 中准备好可独立调起的 `R + nlmixr2` 或 `PK-Sim CLI` 测试环境，确认许可证文件抓取与非零退出码处理；
  * **扩展交换契约设计**：先扩展 `engine_exchange` / 新建专用适配器契约并在 `schema_export.py` 冻结（涵盖模型版本、随机种子、收敛诊断码、原始响应字节哈希）；
  * **测试分层隔离设计**：为未安装 R/PK-Sim 的常规开发者和默认 GitHub CI 准备基于真实输出快照的回放夹具测试，通过 `pytest` marker 将真正拉起外部引擎容器的端到端测试隔离为按需触发。

#### 备选路线 C：多批次证据湖与跨生态实用工具深化（提升团队科研日常吞吐）
* **目标切片**：
  1. **基于 Parquet + DuckDB 的可选 `[lakehouse]` 查询包**：跨多个 `ResultBundle` 目录对靶点、化合物、`CL` / `AUC`、BLQ 比例与 `PredictionAuditReport` 做零运维联邦扫描。
  2. **CADD（SDGR）与化学信息学可选 `[cheminfo]` 桥接**：可选调用 RDKit 校验 `Compound` 的 SMILES/精确分子量一致性；支持一键导入 Maestro / QikProp / LiveDesign 预测属性表并自动降级绑定 `evidence_type="predicted"` 接入 `audit-predictions`。
* **动工前必须具备的条件**：
  * 在 `pyproject.toml` 中明确以 `[project.optional-dependencies]` 隔离重型库，确保默认 `pip install pharmacoweave` 与核心单测仍零额外重量级依赖；
  * 编写导入守卫测试，验证未安装可选库时核心 CLI 与分析模块行为不受任何影响。

### Step 4：契约兼容性与 CI 门禁协同

1. **契约版本管控**：尽量保持既有 `0.1.0` 研究目录契约与 `0.2.2` 暴露模拟契约向后兼容；任何新增模型或交换结构，必须首先在 `src/pharmacoweave/schema_export.py` 注册并通过 `tests/schema_contracts/test_schemas.py` 逐字段一致性检查。
2. **严守负向回归防线**：在放行 `population_pk`、`pbpk`、`qsp` 或 `pkpd` 的某一项具体子模型时，不得直接撤销 `run_in_process` / `fit_indirect_response` / `fit_effect_lag` 对其余未验证场景的全局拒算保护，必须维持“白名单显式准入、其余一律明确抛出 `PlannedCapabilityError` 或 `AnalysisError`”。

---

## 四、 推荐的下一阶段实施顺序（建议规划）

| 阶段 | 建议聚焦事项 | 前置具备条件 | 核心验收标准 | 本阶段明确不做 |
|---|---|---|---|---|
| **0.2.10 收尾** | 宽表导入与氟氯西林公开基准，补齐 Notebook、文档和三室报告横幅 | Python 3.11/3.12 + `.[dev]` 环境 | 双版本 `ruff`、`mypy`、全量 `pytest`，Notebook 端到端执行 | 新模型留给后续里程碑 |
| **`0.2.11` 候选** | 独立破坏性采样 NCA | 声明队列和名义时点，冻结独立参考和失败用例 | AUC、SE、自由度与参考一致，排除记录进入可核验 Bundle | 跨时点重复采样需另立基准 |
| **下一科学里程碑（已实现，Unreleased）** | 显式不规则给药线性叠加模拟（`schedule_exposure.schema.json`）与固定 `E0`/`Hill` + 1c IV bolus PK 驱动的效应室 $k_{e0}$/$E_{\max}$/$EC_{50}$ 链接拟合（`effect_compartment_fit.schema.json`） | 已冻结 60 位 `Decimal` 独立参考及滞后/洗脱/病态失败用例 | 已由 `test_explicit_schedule_exposure.py`、`test_effect_compartment_fit.py` 与 `verify_bundle` 通过全量回归 | 跨时点稀疏重复 PK NCA、动态全身 PBPK、QSP 网络及 `fit_effect_lag()`/`fit_indirect_response()` 保持拒绝 |
| **外部适配和多批次查询** | `nlmixr2` 结构化适配与 DuckDB 多 Bundle 查询独立立项 | 前者需要真实引擎输出，后者需要代表性的多个可校验结果包 | 各自通过真实运行或历史包兼容回归 | 可选工具保持在核心依赖之外 |

---

## 五、 持续约束（不可妥协的红线）

1. 新算法必须先有**仓库外独立计算的冻结数值参考**与**不可辨识/边界失败用例**，再编写公开函数。
2. 负结果、BLQ/高于 ULOQ 删失点、排除原因与模型局限性必须留在结构化产物中，严禁用 `0` 或均值静默抹除。
3. 预测（`predicted`）、估算（`estimated`）、实测（`observed`）、绝对清除率（`CL`）与表观清除率（`CL/F`）保持严格类型与语义隔离。
4. 全系统维持 **Research Use Only**，坚决拒绝生成临床给药建议、人体起始剂量或任何监管申报合规性承诺。
