# 验证

0.0.6 在 0.0.5 统计加固与 Phase 2 全链路落盘之上，补齐了单次血管外给药与静脉恒速输注 NCA 的 50 位十进制独立手算冻结参考、一室血管外吸收与二室静脉推注加权非线性拟合基准（含不可辨识拒算门禁），以及显式分子量支撑的质量–摩尔量纲互转验证。

## 已自动执行的检查

### 实验药理扩展、结构文件与机制模型

2026-12-10，本轮工作区在 Windows Python 3.12.9（指定 Conda 解释器派生）与 Python 3.11.16 各通过 **343 项测试**，均为零失败、零跳过。Ruff 通过，mypy 检查 101 个源文件通过。从全新环境安装带可选 MCP 依赖的 wheel 后重新执行分析。核对了包内的 49 份 Schema 以及 103 个 Python 源文件与报告模板。wheel 的 SHA-256 为 `c14eea165f63c24285249120b03d606b0afe3b3d6984c61bc27e7333bad4efd7`，对应本地工作区构建。

| 独立检查 | 实际结果 |
|---|---|
| 终点族 | 合成匹配设计的 TG 纳入 8 对，TC 因缺一个成员纳入 7 对。整笼设计的 TG 纳入处理与对照各 4 笼，TC 纳入处理 4 笼、对照 3 笼。独立的成对 t 检验和对笼均值的 Welch 检验复核同时区间，无法估计的终点仍占家族分母。[对照设计回归](../tests/regression/test_endpoint_family.py) |
| 真实孔板 | 公开 GDSC 的 13 块板、6 个制板日期、4 个药物。用另一份脚本从原始 CSV 重算 Z′、各浓度的中位数及所有 9 个可估 IC50。独立优化器所得效力与生产实现的最大相对差为 `1.14e-5` 以内。其余 15 个组合随结果报告具体原因。[来源与结果](../examples/data/gdsc_a375/README.md) · [独立复算](../examples/data/gdsc_a375/check_repeatability.py) |
| 真实结构导出 | CDK2 的 25 条有向 FEP+ 边，Bennett 与循环闭合校正的 RMSE 分别为 1.17481 和 1.16404 kcal/mol。16 个配体经实验均值锚定后的 RMSE 为 0.89803 kcal/mol。Glide SDF 的 7 个配体、32 个姿势与同一运行的原生 CSV 对照，最大差 0.0004571，符合 CSV 的三位小数精度。Desmond 原表的 1,001 帧 × 6 个 RMSD 列与 NumPy 的独立读取逐值相等，时钟来自已保存的原始运行配置。[原始记录与列定义](../examples/data/structural_exports/README.md) |
| 群体 PK | 合成静脉一室模型以平衡设计的闭式结果及 statsmodels MixedLM 的 ML 拟合复核。真实口服数据使用独立的稠密协方差、Cholesky 分解和 Nelder–Mead 优化器，从原始宽表重算。典型 V/F、CL/F、速率、两项标准差和边际对数似然与生产实现的最大相对差为 `7.29e-8` 以内。从 144 个位置选入 121 个定量值，保留 11 个 BLQ、12 个缺测。[独立脚本](../examples/data/mechanistic_models/check_population_reference.py) |
| 动态 PBPK、QSP | 六个血液／组织药量状态加累计消除量的矩阵指数与独立 ODE 数值解的最大绝对差为 `2.63e-13` mg，10 mg 输入的最大质量守恒误差为 `1.07e-14` mg。五池骨髓反馈模型在 9 个输出时点与独立 RK4 的最大绝对差为 `8.74e-10`，单位为 10⁹/L。本例输出网格上的最低循环值出现在 96 h。两例均使用明示的合成参数。[固定参照生成器](../tests/regression/build_mechanistic_reference.py) · [回归用例](../tests/regression/test_mechanistic_models.py) |
| 归档与只读查询 | 实际安装包产出 13 个结果包，299/299 个登记文件通过 SHA-256 校验，包核验无警告。结构、孔板及模型比较页分别核对 21、44、15 个本地来源链接。实际 stdio 客户端验证摘要绑定、分页、查询及超出选中研究／运行范围时的拒绝。真实 REDOX 导入含 338 个结构行，符合严格同批通透性条件的配对数为 0。[只读集成检查](../tests/integration/test_gdsc_and_comparison_mcp.py) |

本机验收根目录为 `results/roadmap-extension-20261210/acceptance/`。`verification.json` 汇总各包摘要、独立数值、比较页链接和安装版 MCP 结果。 `gdsc-comparison.html`、`structure-comparison.html` 和 `models-comparison.html` 可直接查看。未取得的真实同批通透性台账、动物组织时间序列、纵向血细胞数据及商业运行环境列在路线图中。[第二轮实施复核](experimental-pharmacology-and-schrodinger-roadmap.md#第二轮实施与验收)

### 实验药理路线图的本地验收

2026-12-10，以 `281f7ab` 为基线的本地工作区在 Windows Python 3.12.9（指定 Conda 环境派生）和 Python 3.11.16 各通过 **331 项测试**，均包含可选 stdio MCP 用例。Ruff 通过，mypy 检查 92 个源文件通过。新建环境独立安装 wheel 后，从安装目录运行四个新 CLI，核对包内 35 份 Schema 与仓库契约一致。该 wheel 的 SHA-256 为 `01cf4bc141184d8728d83d23ce0e3112b520e4ac0c35f866a3ad4b9729e8baca`。本记录对应本地工作区构建，包版本沿用 `0.2.10`。

| 检查 | 结果 |
|---|---|
| 公开动物研究 | 从已核对 SHA-256 的图 8 源 ZIP 重建图 8I 的 16 个数据单元。指定 Conda 环境的 SciPy 1.15.3 独立计算 Welch 区间，安装版 CLI 使用 SciPy 1.18.1，两端区间端点的最大绝对差为 `1.36e-10` mg/g。归档含逐动物决定和原始数据位置。[数据、假设与命令](../examples/data/mk8245_liver_tg/README.md) |
| 合成孔板 | 两次独立实验、每次九个浓度、每浓度两个技术孔。四参数曲线分别恢复 3 和 12 µM，几何均值 6 µM，板级 Z′ 均为 0.9867。回归另覆盖增加技术重复、重复孔地址、阴阳性对照失去分离、范围截断和丢失读数。[回归用例](../tests/regression/test_plate_response.py) |
| 合成跨研究视图 | 安装版使用两份含显式候选 ID 的合成结果包，按药物展开原始记录、逐个体 AUC 和板曲线。本次 HTML 的 19 个文件链接均可解析。动物药效、合成孔板、合成口服 PK 结果包分别核验 23/23、23/23、24/24 个登记文件，均无警告。[集成检查](../tests/integration/test_compound_comparison.py) |
| 真实导出格式 | REDOX 的 `benzo_prince/qikprop.csv` 含 338 个结构行，读得 338 个 QPPCaco、338 个 QPlogPo/w。示例映射明确指定两个唯一导出身份，其余 336 行保留 `unmapped_export_identity`。两个已映射身份均无同批实测通透性。原始 CSV 未记录软件版本。[固定版本原始文件](https://github.com/sohahassoun/REDOX/blob/ac1ea23a80d185c706bbc7843e1645d8ed65bd17/datasets/benzo_prince/qikprop.csv) · [研究数据和计算方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC12980426/) |
| 预测偏差 | 独立合成样例中，1000 nm/s 的预测与 0.5 µm/s 的相容测量相差 `5e-5` cm/s，倍数误差为 2。预测 logP −0.6 与实测 −1.1 的有符号差为 +0.5。条件不相容、批次未知及重复结构身份都有明确处理。[审计用例](../tests/regression/test_qikprop.py) |

公开导出的 SHA-256 为 `0c0b225f854d5682af05033bbbcb66b6b3e67a67e956a75b252619e1e98fae93`。以下命令重放格式验收。真实读板仪的精度、QikProp 预测对具体实验体系的准确度及商业引擎运行仍需对应数据和环境。

```powershell
curl.exe -fL https://raw.githubusercontent.com/sohahassoun/REDOX/ac1ea23a80d185c706bbc7843e1645d8ed65bd17/datasets/benzo_prince/qikprop.csv -o results/benzo_prince_qikprop.csv
Get-FileHash results/benzo_prince_qikprop.csv
pharmacoweave audit-qikprop results/benzo_prince_qikprop.csv --design examples/data/qikprop_audit/public_redox_design.json
```

本机的 `results/experimental-pharmacology-20261210/acceptance-final/validation.json` 记录 wheel、上游文件和三个结果包的摘要，同目录保留独立统计输出、原始命令结果及可浏览报告。复现研究与孔板的入口见路线图。[实施复核](experimental-pharmacology-and-schrodinger-roadmap.md#2026-12-10-实施复核)

### 2026-12-10 药效终点与跨项目交接

在 Windows 上，以指定 Conda Python 3.12.9 建立隔离环境，安装锁定的开发依赖和 MCP SDK 1.26.0，全量测试 312 项通过。另一套 Python 3.11.16 核心环境通过 311 项，跳过需要可选 SDK 的 stdio 用例。Ruff 检查和 mypy 类型检查均通过。

- 上游实际 `review-compounds` 写出三条合成记录，接收端按显式 ID 选中两条，逐字段与原归档比对。归档摘要不符、成员损坏、未知版本、重复登记和合成记录接入真实类别均有拒绝用例。[固定上游清单](../examples/cross_project_demo/thera_review/archive/manifest.json)
- 两名合成受试者共三条药效记录，一人有两次定量值，另一人仅有缺测。检查 JSON、结果包、HTML 入口和实际 MCP 客户端的数值、分页及来源。核验示例结果包的 22 个登记文件均通过 SHA-256 校验。[交接与 stdio 测试](../tests/integration/test_endpoint_assessment.py)
- 独立安装构建出的 wheel 后，从安装目录运行 CLI 复现了同一报告，再用实际 stdio 客户端查询该 wheel 的两个工具，返回的药效行和上游记录均与包内 JSON 一致。wheel 内含 28 份 Schema。当前 SDK 与锁定的 `pydantic-settings` 在启动时向 stderr 输出一条 `lifespan` 类型解析警告，所测查询正常返回。
- 区间和事件时间效应保留各自的时间语义。直接与效应室拟合对有标识的异质终点和排除记录执行检查，缺少死亡计数和组织病理分级时拒绝生成相应记录。[观测桥接回归](../tests/unit/test_observation_bridge.py) · [直接 Emax 回归](../tests/unit/test_emax.py) · [效应室回归](../tests/regression/test_effect_compartment_fit.py)

本次交接检验的是文件、身份、数值与软件行为。该合成试点没有可用于估计治疗组与对照组差异的真实研究数据。项目内公开氟氯西林回归覆盖 PK。

### 研究数据与现有分析

- 单位维度和换算，含显式分子量下的质量–摩尔量纲互转与无分子量拒算。
- 单条记录规则：时区、BLQ、零浓度、输注时长、`CL` 与 `CL/F` 及 `Vz` 与 `Vz/F` 语义隔离、置信区间上下界顺序。
- 关系规则：外键、时钟、LLOQ、基质、未审核身份链接、临床数据的研究用提示。
- BLQ 策略与派生观测表不修改原观测；有偏替换必须 `acknowledge_bias=true`；平行样聚合计算 CV% 且不把 BLQ 平均为 0。
- 合成研究在 strict 模式下零错误、零警告。
- CSV、TSV、Parquet 往返后数值和校验结果保持一致。
- 结果包的文件哈希、`research_only`、分析缺席声明、Phase 2 落盘表及自动生成的 `PharmacologyEvidence`。
- 逐份比对注册的 JSON Schema 与 Pydantic 模型，检查证据夹具的文件结构、证据来源及等级。

本地与 CI 运行：

```bash
pip install -e ".[dev]"
python -m pharmacoweave.schema_export
ruff check src tests examples
mypy src/pharmacoweave
pytest
```

CI 在 Python 3.11 和 3.12 上执行 lint、类型检查和测试。

## 合成基准

`examples/data/iv_bolus_single_dose/`：

| 量 | 值 |
|---|---|
| 给药 | 1 mg/kg 静脉推注 |
| CL | 0.20 L/h/kg |
| V | 1.0 L/kg |
| 受试者体重 | 0.25 kg 与 0.30 kg |
| C(0) | 1 µg/mL |
| t½ | ln(2) / 0.2 h |
| AUC∞ | 5 µg·h/mL |
| LLOQ | 0.01 µg/mL |
| 24 h | 低于 LLOQ，状态 BLQ，无数值 |

`tests/numerical_benchmarks/test_iv_bolus_truth.py` 锁定这些靶值。

## 0.0.2 已经核对的数值

无噪声一室曲线（CL = 0.05 L/h，V = 0.25 L，剂量 0.25 mg）上：

- AUC∞ 等于 Dose/CL = 5 mg·h/L
- λz 等于 0.2 1/h，t½ 等于 ln(2)/0.2 h
- CL 和 Vz 回到 0.05 L/h 和 0.25 L
- 只有两个定量点时不报告 t½ 和 AUC∞
- 采样很早时 AUC∞ 仍可计算，外推比例高于 0.20，`auc_inf_is_reportable` 为 false
- 合成例子里的 24 h BLQ 被省略，AUC_last 对应积分到 12 h
- 对数线性拟合在同一曲线上回收 CL 和 V；浓度随时间上升时不给出清除率

这些检查在 `tests/numerical_benchmarks/test_nca_iv_bolus.py`。终末相选窗规则固定为 `pharmacoweave.lambda_z.adjusted_r2.v1`。

## 0.0.3 冻结参考和加权拟合

`tests/regression/iv_bolus_quiet_nca.json` 用 50 位十进制运算独立计算无噪声例子的梯形 NCA。`tests/regression/test_iv_bolus_quiet_reference.py` 要求相对误差不超过下表：

| 量 | 误差上限 |
|---|---|
| AUC_last、AUC∞、外推比例、λz、t½、CL、Vz、终末相 adjusted R² | 相对 1e-9 |
| Cmax | 相对 1e-12 |
| Tmax | 绝对 1e-12 h |

`examples/data/iv_bolus_noisy/`（剂量 1 mg，CL = 0.40 L/h，V = 2.0 L）要求 `1/y` 和 `1/y^2` 加权非线性最小二乘都在 **相对误差 10%** 以内回收 CL 和 V。

## 0.0.4 直接效应、体外 ADME、毒理和证据

`examples/direct_effect_and_evidence.py`（E0 = 10 percent，Emax = 80 percent，EC50 = 8 mg/L，Hill = 1）在 `tests/numerical_benchmarks/test_direct_emax.py` 中要求无噪声 Emax 和 EC50 的相对误差不超过 **1e-8**，预测点 `evidence_grade` 为 `predicted`。体外记录拒绝血浆清除率单位 `L/h`，`scale_to_in_vivo_clearance` 与 `dosing_recommendation` 始终拒绝执行。

## 0.0.5 原始尺度带噪 Emax、Sigmoid Hill、标准误与诊断图

`examples/noisy_emax_case.py` 与 `tests/numerical_benchmarks/test_noisy_emax.py` 锁定原始效应尺度阻尼 Levenberg–Marquardt 求解器的验收标准：

- **带噪直接效应 Emax（含低浓度跨越基线波动与 BLQ 删失点）**：低浓度点 `9.45 percent < E0 = 10.0 percent` 时，传统 `method="linearized"` 因双倒数符号翻转而失败；原始尺度 `nonlinear_ls` 正常收敛，在 **15%** 相对误差内回收真值（Emax = 80 percent，EC50 = 8 mg/L），且 95% 置信区间覆盖真值。
- **无噪声与带噪 Sigmoid Emax（`fit_sigmoid_emax` / `estimate_hill`）**：无噪声曲线（Hill = 2.0）在 **1e-6** 相对误差内精确回收 `Emax`、`EC50` 和 `hill`；带噪曲线在 **20%–25%** 相对误差内稳健回收三参数并给出对数尺度正值 95% 置信区间。
- **退化与不可辨识拒算保护**：仅覆盖线性区（`EC50` 超出最高测试浓度 1.25 倍）、全部落在高浓度平台、阶跃断层缺少 10%–90% 过渡区观测、海森曲率比退化、或 Sigmoid 定量点少于 4 个时，诊断强制为 `fail`，不输出 `EC50` 或 `hill`。
- **PK WNLS 渐近不确定度**：`tests/numerical_benchmarks/test_wnls_iv_bolus.py` 校验 `ParameterEstimate` 的 `standard_error`、`ci_lower`、`ci_upper` 和 `ci_level == 0.95`，在带噪合成曲线上 95% CI 覆盖真值 `CL = 0.40 L/h` 与 `V = 2.0 L`。
- **原生 SVG 诊断图**：`tests/unit/test_fit_figures.py` 通过 XML 解析器校验 `concentration_time_semilog.svg`、`weighted_residuals.svg` 和 `concentration_effect.svg`，确认 LLOQ 线、终末相标记和 Emax 曲线渲染正常且绝不把 BLQ 画成 0。

## 0.0.6 血管外/输注冻结参考、房室扩展与显式分子量换算

- **单次口服与静脉恒速输注冻结 NCA 参考**：`tests/regression/oral_quiet_nca.json`（`examples/data/oral_single_dose/`，两只大鼠，表观参数 `CL/F`、`Vz/F`）与 `tests/regression/iv_infusion_quiet_nca.json`（`examples/data/iv_infusion_single_dose/`，0.5 h 恒速静脉输注）均通过 50 位十进制独立手算生成。`test_oral_quiet_reference.py` 与 `test_iv_infusion_quiet_reference.py` 按与 `iv_bolus_quiet_nca.json` 相同的 1e-9 / 1e-12 误差上限严格锁死梯形积分、终末相选窗及表观/静脉语义字段。
- **一室血管外吸收拟合（`fit_one_compartment_extravascular`）**：`tests/numerical_benchmarks/test_extravascular_and_two_compartment.py` 核验无噪声与带噪合成曲线在相对误差上限内回收 `ka`、`CL/F`、`V/F` 及正值对数尺度 95% CI；缺少达峰前上升点、达峰后点不足或 `ka ≈ ke` 发生 flip-flop 混淆时强制诊断为 `fail`，不输出参数。
- **二室静脉推注双指数拟合（`fit_two_compartment_iv_bolus`）**：核验无噪声（`examples/data/two_compartment_iv_bolus/`，`CL = 0.25 L/h`、`V1 = 0.50 L`、`Q = 0.50 L/h`、`V2 = 1.0 L`）与带噪曲线回收四参数及 95% CI；单指数数据传入二室模型发生快慢相坍缩（`alpha / beta < 1.25` 或曲率退化）时强制诊断为 `fail`。
- **显式分子量换算**：`tests/unit/test_units.py` 校验 `convert_with_molecular_weight` 与 `Compound.convert_quantity` 在给定正分子量（`g/mol`、`Da`、`kDa`）时精确互转质量与摩尔浓度/剂量/AUC，并验证 `convert()` 或缺失分子量时持续拒绝跨量纲互转。

## 0.0.7 显式生理假设探索性 IVIVE 与预测校准审计

- **Well-Stirred IVIVE 手算解析基准**：`tests/numerical_benchmarks/test_ivive_and_prediction_audit.py` 针对微粒体与肝细胞 CLint，基于 Yang et al. (2007) 经典方程（包含培养非特异性结合校正 $\text{CL}_{\text{int,u,vitro}} = \text{CL}_{\text{int,app}} / f_{u,\text{inc}}$、全血游离分数 $f_{u,b} = f_{u,p} / R_{b/p}$、全血肝清除率 $\text{CL}_{H,b} = Q_H f_{u,b} \text{CL}_{\text{int,u,H}} / (Q_H + f_{u,b} \text{CL}_{\text{int,u,H}})$ 与血浆肝清除率 $\text{CL}_{H,p} = R_{b/p} \cdot \text{CL}_{H,b}$），手算验证相对误差不超过 **1e-6**。
- **高低清除率渐近极限验证**：在极低清除率极限下核验 $\text{CL}_{H,b} \to f_{u,b} \cdot \text{CL}_{\text{int,u,H}}$；在极高清除率极限下核验 $\text{CL}_{H,b} \to Q_H$ 且肝提取率 $E_H \to 1.0$；验证生理参数缺失 MPPGL/HPGL 或跨化合物借用蛋白结合记录时抛出 `AnalysisError`，调用 `human_starting_dose_from_ivive` 坚决拒绝推导人体起始剂量。
- **先验预测对体内估算折叠误差审计**：`audit_study_predictions` / `audit_evidence_predictions` 严格核验比值 $P/O$、对称折叠误差 $\max(P/O, O/P)$、$\log_{10}$ 误差、2 倍/3 倍阈值标记以及按 `measurement_type` 分组的 AFE（$10^{\frac{1}{N}\sum \log_{10}(P/O)}$）与 AAFE（$10^{\frac{1}{N}\sum |\log_{10}(P/O)|}$），验证在 2 倍高估与 2 倍低估并存时 AFE 正负偏差抵消为 1.0 而 AAFE 保持 2.0，防止跨参数偏差相消。
- **严格语义隔离与量纲自适应**：核验基于受试者体重的单位缩放（$\text{L/h/kg} \to \text{L/h}$）与基于化合物分子量的摩尔–质量换算；核验绝对与表观清除率（$CL$ vs $CL/F$）、通用与二室参数（排除 $Q$、$V2$）、母药与代谢物完全隔离不混同；核验输入证据只读不可变，非预测性先验或非估算性后验输入抛出 `ContractViolation`。
- **Schema 与结果包落盘**：`schemas/prediction_audit.schema.json` 导出并严格冻结，校验 `analysis/ivive_predictions.parquet`、`analysis/prediction_audit.json` 与 HTML 报告内嵌表格。

## 0.1.0 跨尺度时序对齐、声明式映射与结果包核验基准

- **跨尺度端到端可追溯基准**：`tests/numerical_benchmarks/test_multiscale_traceability.py` 核验给药事件（`DOSE-SUBJ-01`）到体内暴露（Cmax / AUC_inf）、再到 EphysWeave 神经表型（海马 CA1 theta 频段功率，$\text{sync\_error} = 8.45\text{ ms} \le 50.0\text{ ms}$）与 OmicsWeave 组学终点（Cyp3a4 表达 log2FC，$\text{sync\_error} = 32.10\text{ ms} \le 50.0\text{ ms}$）、最终溯源至原始文件 SHA-256 摘要的全链条精确对应（`traceability_path` 与 `derived_from` 四跳完整性）。
- **认识论与物理时钟硬性边界**：核验未审核或被拒绝的受试者身份链接（`review_status != ReviewStatus.ACCEPTED`）直接抛出 `AlignmentError`；时钟同步抖动超过声明阈值（$\text{sync\_error\_ms} > \text{max\_allowed\_sync\_error\_ms}$）直接抛出 `AlignmentError`；严守**代谢通量绝非浓度**底线，Omics 反应通量声明为浓度或附带浓度量纲时直接触发 `ContractViolation` 拒算。
- **声明式原始异构表映射基准**：`tests/unit/test_ingest_mapping.py` 校验由 `animals.csv`、`dosing.csv`、`pk_concentrations.csv` 与 `ingest_mapping.yaml` 构建的完整研究，严格核验原始实验文件 SHA-256 哈希完整保存在 `study.source_files`（`role="raw_<table_name>"`），且转换后的规范数据通过 `study.check()` 校验。
- **结果包离线哈希核验与差异对比基准**：`tests/unit/test_bundle_verify_and_diff.py` 校验 `verify_bundle` 对健康包返回 `is_valid=True`、对单字节篡改文件或丢失文件精准返回 `is_valid=False` 并指明破坏文件；核验 `diff_bundles` 对相同包返回 `identical=True`，对参数被修改 50% 的分析表返回 `identical=False` 并计算出精确相对误差（0.3333）。

## 0.2.0 探索性暴露区间与进程外参考引擎

- **闭式解析基准**：`tests/numerical_benchmarks/test_exposure_simulation.py` 锁定剂量 0.25 mg、CL = 0.05 L/h、V = 0.05 L 的一室静脉推注：Cmax = 5 mg/L，AUC∞ = 5 mg·h/L，t½ = ln(2) h，1 mg/L 以上时间为 ln(5) h。输注峰浓度对照 `iv_infusion_concentration`，相对误差不超过 **1e-12**。血管外曲线的 Cmax 对照 Bateman 函数，同样不超过 **1e-12**，并且参数名只有 `CL_over_F` 与 `V_over_F`。
- **终末相命名**：`ka < kel` 时 `terminal_rate_name="ka"`；`ka = kel` 时使用极限形式并记为 `ka_equals_kel`。
- **不确定度语义**：只扰动 V 时 AUC∞ 的 5/50/95 分位与点估计相同；只扰动 CL 时 Cmax 分位与点估计相同。分位带的说明文字写明它不是置信区间或治疗窗。
- **引擎边界**：`tests/unit/test_engine_adapter.py` 要求 `supported_backends()` 只有 `pharmacoweave-analytical`，子进程结果与进程内结果相对误差不超过 **1e-12**，并且 `nlmixr2` / `pk-sim` 在启动子进程之前被拒绝。源码不导入这些引擎。
- **给药建议**：`dosing_recommendation` 与 `human_starting_dose_from_simulation` 抛出 `ContractViolation`。

## 0.2.1 重复给药与稳态

- **重复静脉推注**：两剂、间隔 1 h、CL = 0.05 L/h、V = 0.05 L、剂量 0.25 mg 时，第二次给药瞬间浓度等于 `5 (1 + e^{-1})` mg/L，AUC∞ = 10 mg·h/L。阈值 3 mg/L 以上的时间等于两段 `ln(Cpeak / 3)` 之和。
- **稳态静脉推注**：间隔 2 h 时，`auc_tau` = 5 mg·h/L，AUC∞ 为空，Cmax = `5 / (1 - e^{-2})` mg/L，蓄积比等于 `1 / (1 - e^{-2})`。
- **稳态输注与二室**：峰浓度对照闭式解，相对误差不超过 **1e-12**。`auc_tau` 分别为 Dose/CL。
- **稳态血管外**：`auc_tau` = Dose/(CL/F)。t = 1 h 的浓度与 40 次单剂量 Bateman 叠加的相对误差不超过 **1e-8**。参数名保持 `CL_over_F`，不出现 `CL`。
- **拒绝**：缺少给药间隔、稳态同时声明有限次数、输注时长不短于给药间隔、稳态时间超出一个给药间隔，都会失败。

## 0.2.2 等剂量间隔 NCA 与对数参数相关

- **稳态静脉推注**：kel = 1 h⁻¹、τ = 2 h、剂量 0.25 mg、V = 0.05 L 的指数间隔上，`linear-up/log-down` 的 `AUC_tau` 相对误差不超过 **1e-12** 地等于 5 mg·h/L，清除率回到 0.05 L/h。AUC∞ 不报告。
- **未声明稳态的重复间隔**：同一单次曲线在 0 到 2 h 的 `AUC_tau` 等于 `5(1-e^{-2})`，清除率保持为空。
- **缺端点**：没有 τ 时刻的定量点时不报告 `AUC_tau`，也不外推。
- **剂量或间隔不等**：`equal_interval_profiles` 直接拒绝。
- **相关矩阵**：`clearance|volume = 0.8`、1500 次抽样时，对数清除率与对数体积的样本相关与 0.8 的绝对差不超过 0.05。相关系数取到 ±1，或 3 个参数的相关矩阵不正定，都会拒绝。

## 0.2.3 一室恒速输注拟合

- **闭式对照**：`tests/numerical_benchmarks/test_iv_infusion_fit.py` 用 `iv_infusion_concentration` 生成剂量 1 mg、输注 0.5 h、CL = 0.2 L/h、V = 1 L 的无噪声曲线。拟合回收的 CL 与 V 相对误差不超过 **1e-8**。报告的预测浓度对照同一函数在估计参数下的取值，相对误差不超过 **1e-12**。对数参数灵敏度对照该函数的中心差分，相对误差不超过 **1e-6**（绝对差不超过 **1e-8**）。
- **标准误**：无噪声曲线的渐近标准误绝对值不超过 **1e-8**，95% 置信区间与点估计的相对差不超过 **5e-8**。
- **失败时不输出清除率**：输注时长缺失或非正、时长不短于最后定量时间、定量点少于三个、浓度没有足够曲率，或输注结束后浓度不下降时，诊断为 `fail`，`estimates` 为空。参数语义是 `CL` 与 `V`，给药途径是 `iv_infusion`。
- **BLQ**：示例研究 `examples/data/iv_infusion_single_dose` 的给药前和 24 h BLQ 不进入拟合，也不被写成 0。该示例浓度以六位小数落盘，CL 与 V 的回收相对误差不超过 **1e-4**。

## 0.2.4 尿药排泄

- **手算对照**：`tests/regression/urine_excretion_quiet.json` 用十进制乘法写明 0–4 h、10 mg/L、0.25 L 的排泄量是 2.5 mg，4–8 h、4 mg/L、0.5 L 的排泄量是 2.0 mg，总量 4.5 mg。血浆 AUC 为 9 mg·h/L 时肾清除是 0.5 L/h。`run_urine_excretion` 与这些数值的相对误差不超过 **1e-12**。
- **不补零**：第二段为 BLQ、缺失体积或超定量上限时，该段排泄量为空，总量和肾清除也为空。理由写明该值没有被替换成 0。区间 0–4 h 与 6–8 h 之间有缺口时，两段排泄量保留，总量和肾清除不汇总。区间重叠时拒绝。
- **与血浆分开**：只含尿药的研究运行血浆 `run_nca` 得到空结果。尿药表没有 `auc_inf`。尿药模块源码不调用血浆梯形积分。

## 0.2.5 调用方进程外引擎槽

- **缺凭证不启动**：`tests/unit/test_caller_engine_slot.py` 把 `subprocess.run` 换成会失败的探针。可执行文件不存在、文件为空、版本为空白，或许可证文本为空白时，都抛出 `AnalysisError`，且探针不被调用。
- **完整凭证才记录**：可执行文件、版本和许可证文本都存在时，结果保存这三项，以及可执行文件、请求和响应的 SHA-256。响应文本与子进程写出的字节一致，不解释成 PharmacoWeave 的估计。`constitutes_dosing_recommendation` 为 false。子进程退出码非 0 时不保存这条运行。
- **内置后端不变**：同一测试要求 `supported_backends()` 仍是 `pharmacoweave-analytical`。`run_backend("nlmixr2")` 与 `run_backend("pk-sim")` 在启动子进程之前拒绝。既有 MIT 参考引擎对照见上文 0.2.0。

## 0.2.6 群体汇总、生理表、周转模型和单组织稳态

- **两阶段汇总**：`tests/regression/two_stage_log_parameters.json` 给出 0.05 与 0.20 L/h。几何均值是 0.10 L/h。对数方差按 `[(ln 0.05 − ln 0.10)^2 + (ln 0.20 − ln 0.10)^2] / 1` 手算。`summarize_log_parameters` 与该手算的相对误差不超过 **1e-12**。混合 `CL` 与 `CL/F`、混合 `V` 与 `V/F`、少于两名受试者、同一参数内受试者重复、非正估计、缺估计或错误量纲时拒绝。其中一组失败时，整次调用不返回任何均值。标准误可以随行保存；1e-6 与 50 的标准误不改变几何均值或对数方差。
- **单位**：`tests/regression/two_stage_canonical_units.json` 把 1 与 4 mL/min 写成 0.06 与 0.24 L/h，几何均值 0.12 L/h；把 500 与 2000 mL 写成 0.5 与 2 L，几何均值 1 L。对数方差是 `2·(ln 2)^2`。相对误差不超过 **1e-12**。
- **生理表**：流量总和不等于心输出量时拒绝。体积为 0、分配系数缺失，或来源说明短于 3 个字符时，记录无法建成。通过的 `PhysiologyTableCheck` 没有浓度、AUC 或清除率字段。重复组织名拒绝。`tests/regression/physiology_flow_tolerance.json` 把平衡容差定为相对 1e-6、绝对 1e-9：落在容差内的流量通过，超出容差的流量拒绝。相对容差用心输出量 2 L/h 检查，绝对容差用心输出量 1e-6 L/h 检查。
- **周转模型**：`tests/regression/linear_turnover.json` 取 kin = 2、kout = 1、R0 = 0。稳态是 2。`R(0) = 0`。`R(1)` 对照 `(kin/kout)·(1−e^{−kout})`，相对误差不超过 **1e-12**。非正速率、负的 R0、时间不递增，或 `estimate_parameters=True` 时拒绝。
- **单组织稳态**：`tests/regression/steady_state_one_tissue.json` 取肝血流 1 L/h、另一组织血流 1 L/h、心输出量 2 L/h、CLint = 1 L/h、输入速率 1 mg/h、Kp_liver = 1、Kp_tissue = 2。肝清除率 0.5 L/h，动脉 2 mg/L，肝 1 mg/L，另一组织 4 mg/L。相对误差不超过 **1e-12**。`time_course=True`、组织不是正好两个，或没有名为 `liver` 的组织时拒绝。
- **群体结果表**：缺列、把 `CL/F` 标成 `CL`、证据等级为 `observed`、把 `predicted` 改标成 `estimated`，或出现 `dosing_recommendation` / `constitutes_dosing_recommendation` 时拒绝。读取过程把 `subprocess.run` 换成会失败的探针，探针不被调用。
- **重型算法仍拒绝**：`population_pk`、`pbpk`、`qsp` 的 `run_in_process` 仍抛出 `PlannedCapabilityError`。这三个包的源码不导入 nlmixr2、rpy2、PK-Sim、NONMEM 或 MoBi。

## 0.2.7 加权两阶段汇总

- **相对标准误相同**：`tests/regression/weighted_two_stage.json` 取 0.05 与 0.20 L/h，标准误为 0.005 与 0.02 L/h。`s / theta` 相同，几何均值是 0.10 L/h，对数方差是 `2·(ln 2)^2`。与 `summarize_log_parameters` 的相对误差不超过 **1e-12**。两名标准误再乘同一个正数，结果不变。绝对标准误相同而点估计不同时，权重不同，几何均值不再是 0.10 L/h。
- **两名受试者、标准误不同**：0.05 L/h 配 0.005 L/h，0.20 L/h 配 0.10 L/h。权重是 100 与 4。几何均值是 `exp((100·ln 0.05 + 4·ln 0.20) / 104)`。对数方差是 `(ln 0.20 − ln 0.05)^2 / 2`。相对误差不超过 **1e-12**。
- **三名受试者**：0.05、0.10、0.20 L/h 配标准误 0.05、0.10、0.10 L/h。权重是 1、1、4。几何均值是 `0.1·√2`，对数方差是 `(7/6)·(ln 2)^2`。相对误差不超过 **1e-12**。该结果与不加权汇总不同。
- **单位**：50 与 200 mL/h，标准误 10 与 40 mL/h，换到 L/h 后与 0.05、0.20 L/h 的等权重结果一致。
- **不退回**：标准误缺失、为 0 或为负时拒绝，且不调用不加权公式代替。其中一组失败时不返回其他组的均值。

## 0.2.8 周转抑制、效应室、三室和已验收记录

- **恒定抑制**：`tests/regression/inhibited_turnover.json` 取 kin = 2、kout = 1、R0 = 0、I = 0.5。稳态是 1，`R(ln 2) = 0.5`，相对误差不超过 **1e-12**。`I = 0` 时与 `simulate_linear_turnover` 的相对误差不超过 **1e-12**。`I = 1` 或 `estimate_parameters=True` 时拒绝。
- **效应室**：`tests/regression/effect_compartment.json` 取 Dose = 1 mg、V = 1 L、CL = 1 L/h、ke0 = 2 h⁻¹。`Ce(0) = 0`，`Ce(ln 2) = 0.5 mg/L`。`ke0 = kel = 1` 时 `Ce(1) = 1/e mg/L`。相对误差不超过 **1e-12**。血浆浓度来自一室静脉推注闭式解。
- **三室**：`tests/regression/three_compartment_iv_bolus.json` 取 Dose = 1 mg、CL = 0.5 L/h、V1 = 1 L、Q2 = 1.5 L/h、V2 = 4 L、Q3 = 0.25 L/h、V3 = 10 L。`C(0) = 1 mg/L`。系数积分 AUC∞ = 2 mg·h/L，相对误差不超过 **1e-12**。无噪声回收和 `fit_three_compartment_iv_bolus_profile` 的相对误差不超过 **1e-4**。拟合报告标准误和 95% 置信区间。点数不足时诊断为失败，估计值为空。
- **命令与结果包**：`accepted-record` 写出的 JSON 与直接调用的相对误差不超过 **1e-12**。结果包文件是 `analysis/accepted_record.json`。`kind` 为 `engine_response` 时拒绝。群体结果表请求不调用 `subprocess.run`。

## 0.2.10 浓度驱动周转、三室单次模拟和审计拟合

- **浓度驱动周转**：`tests/regression/concentration_turnover.json`。`kin = kout = kel = 1`、`R0 = 0` 时 `R(1) = 1/e`。`kin = kout = 2`、`kel = 1` 时，`R(ln 2)` 的驱动项是 0.5。相对误差不超过 **1e-12**。血浆浓度来自一室静脉推注闭式解。`estimate_parameters=True` 时拒绝。
- **三室单次模拟**：`tests/regression/three_compartment_exposure.json`。`C(0) = 1 mg/L`，`AUC∞ = 2 mg·h/L`，相对误差不超过 **1e-12**。终末速率名是 `gamma`。`n_doses = 2` 时请求无法建成。
- **审计拟合选项**：三室拟合导出的 `CL` 证据与 0.5 L/h 的相对误差不超过 **1e-4**。`audit-predictions --help` 列出 `three_compartment_iv_bolus`。

## 公开氟氯西林 PK 基准

- [Gardiner 等人的 S1 Dataset](https://doi.org/10.1371/journal.pone.0199370.s001) 提供空腹单次口服后的总血浆浓度。宽表导入在 144 个原始时间位置保留 121 个定量、11 个 BLQ 和 12 个无可用定量值的零时刻记录。
- 冻结参考从出版方工作簿独立计算。逐受试者核对 Cmax、Tmax、AUC_last、λz、终末半衰期、AUC∞、外推比例与 CL/F，数值容差为相对 `1e-10`、绝对 `1e-12`。另用更严格的终末相阈值验证参数撤回。
- 回归覆盖宽表导入、规范 CSV、TSV 和 Parquet 目录往返、NCA 结果包生成、离线哈希核验及原始 CSV 溯源。三室拟合的 HTML 报告另有专用横幅回归。
- CLI 和 Notebook 生成的结果包都包含 `manifest.sha256`。核验读取该摘要并与 `manifest.json` 比对，另逐项核对清单中的文件。修改清单后保留旧摘要会导致核验失败。
- [可运行 Notebook](../examples/flucloxacillin_fasting_nca.ipynb) 从宽表生成规范 Parquet 目录，执行逐人 NCA 核对与结果包校验。数据出处、再生成步骤和处理假设见[基准说明](../examples/data/flucloxacillin_fasting/README.md)。

## 破坏性采样 NCA 候选

- 方法依据 [Bailer（1988）](https://doi.org/10.1007/BF01062139) 和 [Nedelman、Gibiansky 与 Lau（1995）](https://doi.org/10.1023/A:1016255124336)。在独立个体与独立时间组假设下，令 $w_i$ 为线性梯形权重、$s_i^2$ 为时点样本方差、$n_i$ 为有效个体数。AUC 为 $\sum_i w_i\bar C_i$，SE 为 $\sqrt{\sum_i w_i^2s_i^2/n_i}$。自由度使用这些独立方差分量做 Satterthwaite 近似。
- [冻结参考](../tests/regression/destructive_sampling_nca.json) 来自预设合成数据和 50 位 Decimal 独立计算，并用 SciPy 1.15.3 的 `trapezoid` 和 `sem` 交叉核对。1、3、6 h 的有效个体数为 2、3、2，均值为 4、7、2 mg/L。窗口 AUC 为 24.5 mg·h/L，SE 为 3.4034296427770228 mg·h/L，自由度为 3.28980078324536。回归相对容差为 `1e-12`。
- 回归检查不等间隔名义时点、实际采样时间偏差、删失、缺样、零方差、样本量不足、重复个体、技术重复、多次给药、剂量一致性及 CLI 与 Bundle 往返。参考数据为合成数据，外部数值核对使用 SciPy，当前尚无真实破坏性采样研究或 PKNCA 运行结果的对照。

## 显式不规则给药叠加与效应室 $k_{e0}$ 链接拟合（Unreleased）

- **显式不规则给药解析叠加**：[冻结参考](../tests/regression/explicit_schedule_exposure.json) 与 [回归测试](../tests/regression/test_explicit_schedule_exposure.py) 验证不规则 1c 静脉推注叠加、`Cmax=6.337833190315367 mg/L`、`Tmax=4.0 h`、`AUC_inf=14.0 mg*h/L` 与超阈值累计时长 `T>2mg/L=2.791330287601211 h`；不等时长 1c 恒速输注（`0.5 h` 与 `1.0 h`，`Cmax=2.199594654911749 mg/L`、`AUC_inf=15.0 mg*h/L`）与 1c 血管外吸收（`AUC_inf=22.5 mg*h/L`）；2c/3c 线性叠加（`AUC_inf == sum(D)/CL`）、相关性对数正态扰动带，以及 `steady_state=True`/倒序/超短窗口拒绝。
- **效应室滞后 $k_{e0}$ 链接估计**：[冻结参考](../tests/regression/effect_compartment_fit.json) 与 [回归测试](../tests/regression/test_effect_compartment_fit.py) 验证明确滞后（`ke0=0.5 1/h`、`kel=0.1 1/h`）与退化极限（`ke0=kel=0.1 1/h`）的参数恢复相对误差 `< 1e-6`、带噪观测恢复及 95% 置信区间真值覆盖、Hill≠1 与分子量摩尔浓度换算；并对无滞后单调衰减、洗脱不足、平缓响应与方向冲突严格返回 `DiagnosticStatus.FAIL` 且置空估计，保留 `fit_effect_lag()` 与 `fit_indirect_response()` 的显式拒绝。

## 明确不做的符合性声明

字段设计参考 ICH M10 的定量限和 QC 概念，以及 ICH M15 的 question of interest 与 context of use。测试通过不等于生物分析方法学验证，也不等于 MIDD 证据已经被监管机构接受。CDISC SEND 导出、21 CFR Part 11 审计追踪和人类受试者访问控制不在本版本。
