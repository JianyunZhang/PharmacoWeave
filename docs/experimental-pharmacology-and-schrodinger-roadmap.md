# PharmacoWeave 药理实验分析能力评估与开发规划

评估日期为 2026-12-10。代码基线为本地提交 `281f7ab`，Python 包版本为 `0.2.10`。下文按该提交实际可调用的功能评估，包括近期加入的单药终点报告、效应室拟合和显式不规则给药模拟。

**PharmacoWeave 已具备研究用药理实验数据分析的基本功能，药代动力学（PK）的验证最充分。** 研究者可以从实际给药和浓度表计算个体暴露，也可以在限定模型下估计浓度–效应关系。要回答“与溶媒对照相比，这个药使主要终点改变了多少，估计有多确定”，下一版应优先补齐对照设计、组间效应量和置信区间。[项目评估](project-evaluation.md) · [现有路线与验收条件](roadmap.md#药效评价与交接的后续验收)

## 当前能够回答的实验问题

| 实验问题 | 当前能力与适用范围 |
|---|---|
| 每个读数来自哪次给药和采样？ | 支持 CSV、TSV、Parquet 及浓度宽表。可沿受试者、实际给药、取样时钟、基质和单位追溯到原始数据，分别查看定量值、低于定量限（BLQ）、缺测和派生值。结果包支持哈希核验。[数据契约](data-contracts.md) |
| 单个受试者的药物暴露是多少？ | 支持非房室分析（NCA），可报告 Cmax、Tmax、AUC、符合条件的终末半衰期及清除率，区分静脉给药的 CL 与血管外给药的表观 CL/F。另有尿药排泄、独立破坏性采样队列的有限窗口 AUC，以及限定的一至三室模型。实测重复给药区间 NCA 要求等剂量、等间隔。对不规则给药，已有功能是按给定参数模拟暴露轨迹。[可执行能力清单](../src/pharmacoweave/core/roadmap.py) |
| 浓度变化与效应变化有什么关系？ | 对明确配对的浓度和效应，可拟合固定基线的直接或 Sigmoid Emax 模型。在一室静脉推注 PK 参数已知、基线和 Hill 系数固定时，还能联合估计效应室的 `ke0`、Emax 和 EC50。真实研究中能否可靠区分这些参数，取决于采样与效应数据。[模型及假设](../src/pharmacoweave/pd_models/specs.py) · [效应室回归用例](../tests/regression/test_effect_compartment_fit.py) |
| 某个药有哪些药效、毒理和代谢证据？ | `assess-endpoints` 按实际给药汇总药效、毒理读数、涉及的个体、定量覆盖及缺测，疗效结论字段固定为 `not_assessed`。空白毒理表表示该研究缺少相应记录。体外通透性、清除率和蛋白结合可以登记，体外到体内外推（IVIVE）在显式生理假设下输出预测。[终点报告实现](../src/pharmacoweave/integrations/endpoint_assessment.py) · [IVIVE 实现](../src/pharmacoweave/dmpk/ivive.py) |

### 验证依据

评估时，在指定 Conda Python 3.12.9 派生的隔离环境中对上述提交运行全量测试，312 项通过，包含可选的本地只读 MCP 查询。[验证记录](validation.md)

**公开人体 PK 数据。** 氟氯西林空腹单次口服案例包含 12 位受试者、144 个采样位置。按研究的定量范围和导入规则，121 个位置有定量值，11 个为 BLQ，12 个零时刻记录无可用定量值。保留实际采样时间后，12 人的 AUC_last 均与按相同规则、用 Decimal 独立计算的参考值吻合。这个案例验证了真实浓度数据的导入和逐人 NCA。[原始研究](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0199370) · [数据及计算规则](../examples/data/flucloxacillin_fasting/README.md) · [逐人回归检查](../tests/regression/test_public_flucloxacillin.py)

**合成药效数据。** 终点示例中有 3 条药效记录，涉及 2 个个体，但只有 1 个个体贡献了定量读数，另一个个体仅有缺测。报告能分别给出记录数、个体数和有定量值的个体数。该示例验证了覆盖统计与追溯，组间疗效仍需有对照的真实数据验证。[终点报告回归用例](../tests/integration/test_endpoint_assessment.py)

## 与薛定谔套件的功能对照

比较依据为 Schrödinger 官方产品说明。双方在同一数据集上的精度和速度有待实测。

| 薛定谔能力 | 对 PharmacoWeave 的开发意义 |
|---|---|
| LiveDesign 将化合物结构、实验测定和预测结果集中在项目视图中，支持研究团队比较候选物。[LiveDesign](https://www.schrodinger.com/platform/products/livedesign/) | 从目前以单个研究结果包为主的报告，扩展到按化合物检索多个研究。每个汇总值仍可回到原始曲线、实验条件和结果包。 |
| QikProp 从小分子三维结构预测理化与 ADME 性质。[QikProp](https://www.schrodinger.com/platform/products/qikprop/) | 导入有来源的预测属性，匹配同一化合物、同一定义和相容实验条件下的测量值，复用现有预测偏差审计。 |
| Glide 用于配体对接，Desmond 用于分子动力学模拟，FEP+ 用于结合自由能等计算。[Glide](https://www.schrodinger.com/platform/products/glide/) · [Desmond](https://www.schrodinger.com/platform/products/desmond/) · [FEP+](https://www.schrodinger.com/platform/products/fep/) | 将结构计算结果及其条件作为上游证据，与本地药理数据关联。结合自由能、细胞效力与动物暴露各有物理含义，分别解释。 |

## 开发顺序与验收

### 1. 对照药效评价

先支持平行两组、单一预设主要终点。登记处理组和对照组的角色、实验单位、终点方向、基线、观察窗和重复结构。现有 `DoseEvent` 要求剂量为正，`Biosample` 要求关联给药事件。设计上需要分别表达溶媒给药与真正未给药的对照，让两类样本都能进入预定比较。[当前实验实体](../src/pharmacoweave/core/entities.py) · [药效评价的研究设计](development-plan.md#76-正式药效评价所需的研究设计)

**验收场景。** 用一份已授权的真实动物研究，回答“处理组相对溶媒组的肝甘油三酯改变了多少”。输出每组独立动物数、有定量值及最终纳入的动物数、缺测和排除原因、带单位的效应量与 95% 置信区间。用独立统计脚本按相同分析规则复算，核对效应量和区间。技术重复归属于对应动物。

### 2. 体外浓度–反应实验

将输入前移到原始孔读数、板图、浓度序列及阳性和阴性对照。完成对照归一化、板内质控和四参数曲线拟合，保留技术复孔与独立实验批次的层级，再汇总各次实验的效力估计。[Assay Guidance Manual 的浓度–反应分析](https://ncbi.nlm.nih.gov/sites/books/NBK91994/?report=printable)

**验收场景。** 从汇总的 IC50 或 EC50 回查原始孔、所属实验、浓度范围及拟合曲线。增加同次实验的复孔后，独立实验数保持正确。浓度范围不足以支持点估计时，报告数据支持的界限或不可估原因。

### 3. 跨研究的化合物比较视图

基于已有结果包、HTML 报告和只读查询，提供按化合物检索的多研究视图。将实际受试物、盐型、批次、制剂、物种、基质、时间窗和测定方法与数值一起展示。沿用 TheraWeave 的显式身份映射与来源引用。[已有交接与查询接口](interoperability.md)

**验收场景。** 对同系列化合物，并排查看体外活性、逐个体暴露、药效和毒理数据的覆盖情况。任一汇总值均可回到对应研究的原始读数或曲线。遇到不同基质、方法或时间窗时，视图能指出影响横向比较的具体条件。

### 4. 薛定谔输出导入与预测审计

先支持一种实际使用的 CSV 或 SDF 导出。保存化合物身份、预测来源、软件版本、属性定义、单位和条件，按性质选择误差指标。已有审计支持预测与体内估计的倍数误差，可复用其中的来源追溯、单位核对和不可比原因记录。[现有预测审计](../src/pharmacoweave/diagnostics/prediction_audit.py) · [既有接口规划](workflow-and-ecosystem-strategy.md)

**验收场景。** 选取同一批化合物，将预测通透性与相容测定体系的实测通透性逐项核对，输出匹配对象、偏差和跳过原因。结合自由能、细胞 EC50 和动物 CL/F 保留各自的名称、量纲和来源，读者可以分别追溯预测、测量及估计。

## 后续模型扩展

下一版优先交付第一项，使一项带对照研究能够产出可独立复算的药效差值和区间。群体 PK、动态全身生理药代模型（PBPK）及复杂定量系统药理模型（QSP）可按实际研究问题、数据量和独立基准再行扩展。当前已有两阶段个体参数汇总、肝加单组织的稳态计算及有限的周转模型。[群体 PK、PBPK 与 QSP 的实现范围](phase4-population-pbpk-qsp.md)

## 2026-12-10 实施复核

### 复现对照药效

从仓库根目录，在已安装当前工作区版本的环境运行以下命令。每次结果包使用新目录。

```powershell
$animal = 'examples/data/mk8245_liver_tg'
pharmacoweave ingest --mapping "$animal/ingest_mapping.yaml" --output-dir results/mk8245-study --format parquet
pharmacoweave compare-endpoint results/mk8245-study --design "$animal/design.json" --bundle results/mk8245-comparison
pharmacoweave verify-bundle results/mk8245-comparison --json
```

组别分母来自 `subjects` 的登记名册。具有实际给药时钟的读数沿原有 `Biosample → DoseEvent` 关联；仅有方案时间、溶媒干预或未给药的读数使用可选的 `endpoint_samples` 表。处理和溶媒样本保留给药来源，未给药样本显式登记为 `untreated`。PK 浓度仍需关联正剂量的实际给药。分析设计固定时间原点、时钟、实际或名义时间和闭区间观察窗。同一物理样本的技术重复以不同重复 ID 标识，合格值先取算术均值。单只动物在同一窗有多个样本时报告歧义。报告保留定量但被排除的行、缺测、缺基线、超窗及排除依据。任一组少于两只纳入动物或两组均无组内变异时，报告可得的差值和区间缺失原因。[设计契约](../schemas/endpoint_design.schema.json) · [结果契约](../schemas/endpoint_comparison.schema.json)
