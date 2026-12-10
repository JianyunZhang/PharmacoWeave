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

上文记录 `281f7ab` 的起点。四项近期需求均有可实现的软件范围。当前工作区复用了研究登记表、原始观测、DMPK 实测记录、TheraWeave 候选 ID 和带 SHA-256 的结果包。SciPy 提供非整数自由度的 t 分位数和有界最小二乘。各项验收依据如下。

| 功能与入口 | 当前可用范围 | 验收证据与适用边界 |
|---|---|---|
| 对照药效 `compare-endpoint` | 两个平行组、以单个受试者为实验单位、一个连续主要终点。支持终末值及同一动物的基线差值，输出处理减对照的均值差及双侧 Welch 95% 区间。 | 公开小鼠研究图 8I 的 16 个读数、原始列位置和独立统计复算均已核对。配对组、整笼分配及多终点推断另需相应设计。[数据出处及复算](../examples/data/mk8245_liver_tg/README.md) |
| 体外效力 `fit-plate` | 按实验、板和孔关联板图与原始信号。由板内对照归一化并检查 Z′，在每个独立实验内拟合自由上下平台的四参数曲线。 | 两个合成实验的相对 IC50 分别为 3、12 µM，几何均值为 6 µM。增加同次实验的技术复孔后，独立实验数仍为 2。真实板读仪数据及特定测定体系的重复性尚待验证。[输入文件](../examples/data/plate_response/) · [回归检查](../tests/regression/test_plate_response.py) |
| 化合物比较 `compare-compounds` | 读取多个已核验的本地结果包，按受试物并排显示体外活性、个体暴露、药效、毒理及 ADME。HTML 可展开记录、查看曲线并打开原包。 | 多研究软件检查覆盖身份映射、同名本地 ID、未知盐型或批次、不同测定条件和来源文件被改动。跨研究展示保留各自的数值和统计单位。[集成检查](../tests/integration/test_compound_comparison.py) |
| Schrödinger 输出 `audit-qikprop` | 离线读取 QikProp CSV，记录导出身份、版本、结构列、属性、原始单元格、单位及文件摘要。审计相容的被动 Caco-2 Papp 和中性分子的辛醇/水 logP。 | 公开 REDOX CSV 的 338 个结构行完成导入。来源研究测定的是氧化还原电位，该文件缺少可配对的同批 Papp。配对、误差计算及跳过原因用合成数据验证。同批实测对照和商业软件重算仍待条件齐备。[公开数据与方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC12980426/) · [合成审计](../examples/data/qikprop_audit/) |

### 复现对照药效

从仓库根目录，在已安装当前工作区版本的环境运行以下命令。每次结果包使用新目录。

```powershell
$animal = 'examples/data/mk8245_liver_tg'
pharmacoweave ingest --mapping "$animal/ingest_mapping.yaml" --output-dir results/mk8245-study --format parquet
pharmacoweave compare-endpoint results/mk8245-study --design "$animal/design.json" --bundle results/mk8245-comparison
pharmacoweave verify-bundle results/mk8245-comparison --json
```

组别分母来自 `subjects` 的登记名册。具有实际给药时钟的读数沿原有 `Biosample → DoseEvent` 关联；仅有方案时间、溶媒干预或未给药的读数使用可选的 `endpoint_samples` 表。处理和溶媒样本保留给药来源，未给药样本显式登记为 `untreated`。PK 浓度仍需关联正剂量的实际给药。分析设计固定时间原点、时钟、实际或名义时间和闭区间观察窗。同一物理样本的技术重复以不同重复 ID 标识，合格值先取算术均值。单只动物在同一窗有多个样本时报告歧义。报告保留定量但被排除的行、缺测、缺基线、超窗及排除依据。任一组少于两只纳入动物或两组均无组内变异时，报告可得的差值和区间缺失原因。[设计契约](../schemas/endpoint_design.schema.json) · [结果契约](../schemas/endpoint_comparison.schema.json)

### 孔板、比较视图与预测审计

```powershell
python -m examples.endpoint_assessment_case results/synthetic-pd-study
$plate = 'examples/data/plate_response'
pharmacoweave fit-plate --protocol "$plate/protocol.json" --layout "$plate/layout.csv" --readings "$plate/readings.csv" --study results/synthetic-pd-study --bundle results/synthetic-plate
pharmacoweave nca examples/data/iv_bolus_single_dose --config configs/nca_single_dose_iv.yaml --bundle results/synthetic-pk --run-id synthetic-pk
pharmacoweave compare-compounds results/synthetic-plate results/synthetic-pk --html results/compound-view.html
$qp = 'examples/data/qikprop_audit'
pharmacoweave audit-qikprop "$qp/predictions.csv" --design "$qp/design.json"
```

**孔板。** 阳性、阴性对照各至少两个有效孔，方案声明阳性信号的原始方向。阴性均值映射为 0%，阳性均值映射为 100%，保留越界响应。Z′ 阈值由方案指定，默认 0.5。先合并同次实验同一浓度的合格孔取中位数，再对各浓度等权拟合。相对 IC50/EC50 是两条拟合平台的中点。当前保守报告规则要求至少五个浓度、估计中点两侧各有两个浓度，观测范围覆盖拟合幅度的 10% 至 90%，残差 RMSE 至多为拟合幅度的 15%。拟合触边、方向错误、失去可辨识性或范围不足时返回具体原因。几何均值附有提供点估计的实验数和尝试的总数。阈值属于当前实现的报告规则，具体实验室可用独立板验证其适用性。[分析依据](https://ncbi.nlm.nih.gov/sites/books/NBK91994/?report=printable) · [孔板实现](../src/pharmacoweave/pd_models/plate_response.py)

**跨研究身份。** `--compound` 可重复指定，经登记的 `theraweave_candidate_id` 可跨研究检索，本地标识可用 `study_id/compound_id` 限定。不同研究复用同一本地编号且身份含混时，查询会提示补充研究范围。视图显示来源研究、运行、实际受试物、盐型、批次、制剂、物种、基质、测法、时间及未知项。含有汇总估计的记录附参数或对应观测的引用。本地 HTML 的原始文件链接随结果包的位置而定。

**预测审计。** 对 Caco-2 通透性，以显式身份、批次、A→B 方向、被动转运和比较方案匹配，双方统一为 cm/s 后输出有符号差、预测/实测比和对称倍数误差。比较方案引用应指向实际的测定条件，包括 pH 和温度。对中性分子的辛醇/水 logP，计算两个对数读数之差。混合或未知转运条件、MDCK、不同批次、重复结构身份、缺失版本及 logD 等均有跳过原因。原始 QikProp 版本未载明时仍可导入属性。REDOX 文件的固定提交、原始摘要和复现命令见验证记录。[验证记录](validation.md#实验药理路线图的本地验收) · [QikProp 官方属性范围](https://www.schrodinger.com/platform/products/qikprop/)

Glide、Desmond、FEP+ 的原生作业执行依赖相应的授权运行环境，专用格式的接收需要实际导出样本。群体 PK、动态全身 PBPK 和复杂 QSP 的扩展仍需明确模型问题、可辨识的数据及独立验证基准。

## 第二轮实施与验收

2026-12-10 在上一轮工作区基础上复核。已有随机化名册、原始孔板、结构计算导出或明确方程的需求可以继续实施。下表列出本轮选用的实验单位、数据和数值参照，以及每项结果能够支持的判断。

| 项目与入口 | 已实现并检验的范围 | 仍需的证据或条件 |
|---|---|---|
| 配对、整笼及多个终点 `compare-endpoint-family` | 同一受试物、同一对照的预设终点族。匹配的平行组按完整配对计算差值和配对 t 区间。整笼随机化先求笼内动物均值，各笼等权，再做 Welch 比较。未提供数值的终点仍计入 Bonferroni 家族大小。输出双侧同时 95% 区间、调整后 P 值、原始动物、分析单位及排除记录。独立组、成对和笼设计均可显式声明。 | 合成分配表与独立 SciPy 计算已复核。真实配对和笼效应需要研究者的分配表。Wu 图 8I 案例继续按该表能够支持的独立组口径解释。 |
| 真实孔板与跨日期重复性 `fit-gdsc` | 实际读取 GDSC 的 A375、Glo、4 天、指定播种密度和药物集的 6,136 条源记录。13 块板归于 6 个制板日期。预先选定 PC-1、NC-1 对照及默认 Z′ ≥ 0.5，6 块板通过。4 个药物、24 个药物与日期组合中有 9 个可估相对 IC50，其余保留 QC 或拟合原因。跨日期几何标准差以倍数表示。 | `DATE_CREATED` 说明制板日期，细胞传代、物理批次及实验室间重复性仍需额外记录。[原始文件及复现](../examples/data/gdsc_a375/README.md) |
| 三类结构计算输出 `import-structure` | FEP+ 21-4 接收有方向的扰动边及校正后的配体表。Glide 保留每个 SD 姿势的 MOL 块、评分、序号和原始字节摘要。Desmond 保留每帧各对齐方式的 RMSD，真实时间可由同时登记的原点、步长及来源恢复。实际验收使用 CDK2 的 25 条边和 16 个配体、Glide 的 32 个姿势及 Desmond 的 1,001 帧。 | 已验证离线接收和计算结果关联。原生作业提交、私有 FMP／轨迹二进制解码与同机性能比较仍需相应授权环境。常见 Windows 安装位置、注册表、PATH 和指定 Python 环境中未发现可运行的套件。[样例、版本与摘要](../examples/data/structural_exports/README.md) |
| 跨研究查询与预测审计 | 比较页现在能关联结构证据、QikProp 属性、终点族及模型结果。可导出 JSON 快照，并用摘要固定的 stdio MCP 分页按研究、运行、本地受试物和证据类型查询。通透性审计可逐字段核对两侧 pH、温度及孵育时间。 | 真实结构证据和研究内 PK 各自可追溯。跨域实物身份和同批 Caco-2 Papp 的测量需有可核对的登记。已有文献列出了被动转运子集与 QikProp 比较，本轮未取得能证明同一物理批次和相容测定条件的配对台账。[公开通透性研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC3383340/) |
| 群体 PK `population-pk` | 单剂量静脉推注或一阶吸收口服，估计典型容积、清除率、共同消除速率、口服吸收速率、个体间和残差对数标准差。用每个受试者的完整相关块计算边际最大似然。公开氟氯西林空腹数据的 12 人、121 个定量点得到 V/F 31.5524 L、CL/F 14.2896 L/h。独立稠密协方差求解复现该结果。 | 当前模型将个体差异限定在浓度尺度，典型 CL 与 V 共用消除速率。口服要求 ka > kel。11 个 BLQ 和 12 个缺测位置保留在排除记录中，结果带删失警告。任意协变量、多随机效应、BLQ 似然及面向人群外推的有效性均需独立验收。[原研究](https://doi.org/10.1371/journal.pone.0199370) |
| 动态 PBPK `dynamic_perfusion` | 全部体积、血流和组织／全血分配系数由调用方提供。给定静脉初始量后，矩阵指数求解肺循环、各组织灌流、可选门静脉回流及肝消除，逐时点报告药量、组织总浓度和累计消除量。以分别写出的流量方程及 DOP853 解核对各时点和质量守恒。 | 此模型采用灌流限制和充分混合假设。外推到特定物种或药物需生理参数和实测血液／组织时间序列。渗透受限、主动转运和完整商业 PBPK 引擎未做等效验证。[灌流模型的质量平衡依据](https://pmc.ncbi.nlm.nih.gov/articles/PMC3314064/) |
| 带反馈的 QSP `feedback_myelosuppression` | 选择 Friberg 骨髓抑制模型。增殖池、三个成熟池和循环池由明确的暴露区间驱动，支持成熟延迟、反馈和停药后恢复。输入 MTT、反馈指数、基线和 Emax／EC50，输出各池预测。独立固定步长 RK4 在原始细胞计数上复算，与生产实现的对数状态积分核对。 | 属于给定参数下的一种网络预测。真实血细胞动态、每种药物的参数估计、一般 SBML 网络或临床剂量预测需要各自数据与参照。[Friberg 等原研究](https://pubmed.ncbi.nlm.nih.gov/12488418/) |

### 新增入口

以下命令在仓库根目录及安装了当前源码的环境运行。结果包使用新的目录。模型例子的生理数值与骨髓参数均为合成参数。

终点族实行完整分析单位规则。某终点的匹配对缺一方，或某笼有成员缺少该终点时，整对或整笼从该项比较中排除。其余终点独立核算可用单位数。动物行和排除原因仍可查阅，失访情况下的结论依赖完整单位的代表性。每项同时区间使用整个预设家族的大小，包括无法估计的项。

```powershell
python -m examples.endpoint_family_case results/paired-demo --design matched_pairs
pharmacoweave compare-endpoint-family results/paired-demo/study --design results/paired-demo/family.json --bundle results/paired-report
pharmacoweave ingest --mapping examples/data/flucloxacillin_fasting/ingest_mapping.yaml --output-dir results/fasting-population-study
$models = 'examples/data/mechanistic_models'
pharmacoweave population-pk results/fasting-population-study --design "$models/flucloxacillin_population.json" --bundle results/fasting-population-fit
pharmacoweave accepted-record "$models/perfusion.json" --study examples/data/iv_bolus_single_dose --bundle results/perfusion-dynamics --run-id perfusion
pharmacoweave accepted-record "$models/myelosuppression.json" --study examples/data/iv_bolus_single_dose --bundle results/marrow-feedback --run-id marrow
$structure = 'examples/data/structural_exports'
pharmacoweave import-structure "$structure/fep-cdk2-edges.csv" --design "$structure/fep.json" --ligands "$structure/fep-cdk2-nodes.csv"
pharmacoweave compare-compounds results/perfusion-dynamics results/marrow-feedback --output results/scenarios.json --html results/scenarios.html
$digest = (Get-FileHash results/scenarios.json).Hash
pharmacoweave mcp --comparison results/scenarios.json --expect-sha256 $digest
```

同一研究在比较页中按 `run_id` 区分各次分析。需要为实际导出创建结果包时，`import-structure`、`fit-gdsc` 和 `audit-qikprop` 可同时接受 `--study` 和 `--bundle`，研究必须登记所选材料。`mcp` 命令需安装 `[mcp]`，由客户端通过 stdio 运行。[独立数值参照](../tests/regression/build_mechanistic_reference.py) · [群体 PK 的第二种实现](../examples/data/mechanistic_models/check_population_reference.py)
