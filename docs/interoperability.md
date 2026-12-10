# 跨项目互操作

当前工作区还支持跨研究的本地只读快照。`compare-compounds ... --output comparison.json` 导出已选择的受试物和结果包。`mcp --comparison comparison.json --expect-sha256 DIGEST` 固定该文件，`list_compounds` 分页列出可查询的研究／运行／本地受试物组合，`query_compound` 读取所选组合的药效、暴露、体外活性、毒理、ADME、结构或模型结果。查询返回快照和结果包摘要，并限制在选定快照范围内。现有单药 `--assessment` 接口仍可单独使用。[命令和数据来源](experimental-pharmacology-and-schrodinger-roadmap.md#新增入口)

药理研究可以独立运行。需要跨项目背景时，通过明确版本的文件与标识符关联。2026-12-10 的工作区已接入 TheraWeave 的化合物审查归档，已有证据交换文件仍按各自的契约读取。PharmacoWeave 生成的药理证据带 `derived_from`。

## 三种现有文件的用途

| 生产者与文件 | 接收入口 | 数据范围 |
|---|---|---|
| OmicsWeave `exchange build` 的 `exchange.json`，`format=omicsweave.analysis-result.exchange`、整数版本 `1` | TheraWeave 的 `exchange validate/import`，伴随实际的 `context.json`、`handoff.json` | 上游运行、比较、物种/命名空间和结果表。样本级数据集也可能随包交付。PharmacoWeave 现有的组学证据附件另用下面的通用证据格式。 |
| TheraWeave `review-compounds` 的完整输出目录，`format=theraweave.compound-review`、`format_version="0.1"` | PharmacoWeave `assess-endpoints --thera-review` 或 Python `assess_endpoints` | 本地受试物的外部来源、体外活性、理化性质、假设与审查记录。 |
| PharmacoWeave 的 `pharmacology-evidence-exchange`，`schema_version="0.1.0"` | `study.attach_candidates(path)`、按来源提供的证据附件入口、`audit-predictions` | 携带证据等级的单个 JSON。预测性清除率可用于与兼容的体内估计比较。原生化合物归档中的 logP、Ki、Kd、IC50、EC50 不会自动生成此类清除率先验。 |

前两种文件由各自生产者维护，包之间独立安装。OmicsWeave 到 TheraWeave 的 `handoff.json` 可分别授权 `local_import` 和 `mcp_read`。派生药理报告可能新增受试者与给药数据，其分享范围需单独核实。下列上游链接按三个仓库位于同级目录解析。[OmicsWeave 总纲 §§5.3–5.5](../../OmicsWeave/docs/omicsweave_theraweave_development_plan.md) · [TheraWeave 写出器](../../TheraWeave/src/theraweave/compounds.py) · [通用证据 Schema](../schemas/evidence_exchange.schema.json)

## TheraWeave 药物交接

1. **发送端。** 在 TheraWeave 环境执行下列命令。`$assessment` 是已完成的上游评估，`$records` 是审查输入文件，`$archive` 是一个新目录。向接收者传送完整目录及交付时登记的清单摘要。输入文件也含 `format=theraweave.compound-review`，它的 `version` 和 `records` 描述的是审查前的载荷。

   ```powershell
   theraweave review-compounds $assessment --compounds $records --output $archive
   (Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $archive 'manifest.json')).Hash
   ```

2. **本地身份。** 研究表 `compounds` 中的 `compound_id` 标识实际受试物，`theraweave_candidate_id` 明确引用上游行的 `compound_id`。名称、靶点名称及两端恰好相同的本地编号都不足以建立映射。盐型、制剂、批次与实际剂量应依据本研究记录核实。只有上游方案、尚待开展实验时可以先登记受试物，未测终点保留空集合。
3. **接收与核验。** 接收器要求清单状态为 `complete`，核对预期清单 SHA-256 及 `context.json`、`compounds.json`、`limits.json` 三个登记成员的大小与 SHA-256，检查行结构和 `record_id` 唯一性。未知版本、文件损坏、缺失映射及合成化合物记录接入非合成研究均返回错误。当前适配范围是这三个成员和当前输出行格式。[接收器](../src/pharmacoweave/integrations/compound_review.py)
4. **保留原意。** 以源 `run_id`、父评估 `parent_run_id`、清单与成员摘要、`record_id` 回查每行。输出保留 `hypothesis_id`、实体与测定物种、命名空间、测定类型、活性类型、关系符、数值、单位、性质依据、引用和审核状态。例如 `IC50 <= 100 nM` 表示特定测定的上界，只有独立的本地浓度–效应拟合才可产出本研究的 EC50。上游资料尚缺方案版本、剂型或批次时，由研究侧另行提供。
5. **取出本地终点。** 按选定药物的 `DoseEvent` 找到 `Biosample`，再读取 `effect` 与 `toxicity` 观测。输出保存受试者、组别、实际给药、采样时钟与相对时间、方法、QC、重复编号、排除原因和原值。`n_subjects` 是该类有记录的个体数，`n_quantified_subjects` 是至少有一个定量值的个体数，`by_status` 给出各状态的行数。药理反应的组间比较另需预设终点和对照。研究只有浓度记录时仍可进行 PK 分析。

**设计药物到实际受试物的交接。** 当前归档可传递上游化合物 ID、干预假设、方向、物种及已有测定或性质。PharmacoWeave 已有 `Compound.name`、`structure_ref`、`formulation_ref` 和成对的 `molecular_weight`、`molecular_weight_unit` 供实验侧登记。对于尚在设计中的药物，下一版上游交接拟增加候选版本、模态、结构或材料标识及制剂/批次来源；身份关系须经审查，再关联本地受试物。拟给剂量属于计划，`DoseEvent` 只登记实际给药。缺少实物、暴露或 PD 测量时，仍可保存候选背景，评价报告将显示对应的覆盖情况。[本地受试物模型](../src/pharmacoweave/core/entities.py) · [后续契约验收](roadmap.md#药效评价与交接的后续验收)

### 可复现的 CLI 交接

在 PharmacoWeave 根目录和已安装包的环境运行。示例只写两个新目录。`$reviewSha` 取自随仓库提供的上游合成归档。其他归档请使用其交付记录中的摘要。[示例来源](../examples/cross_project_demo/README.md) · [接收报告 Schema](../schemas/endpoint_assessment.schema.json)

```powershell
$study = 'results/endpoint-example-study'
$bundle = 'results/endpoint-example-run'
$archive = 'examples/cross_project_demo/thera_review/archive'
$reviewSha = '96cd89dd3f6c590d8e83c06e16c4862e134aee18481360e4984c929956e4513c'
python -m examples.endpoint_assessment_case $study
pharmacoweave assess-endpoints $study --compound PW-0001 --thera-review $archive --expect-sha256 $reviewSha --bundle $bundle --run-id demo-pd-001
pharmacoweave verify-bundle $bundle --json
```

`assess-endpoints` 成功时退出码为 0，stdout 是完整 JSON；研究或交接校验失败时退出码为 2，stderr 给出错误。省略成对的 `--thera-review` 和 `--expect-sha256` 即可评价独立研究。`--bundle` 将同一内容写到 `analysis/endpoint_assessment.json`，在 HTML 中提供入口，并用 `manifest.source_bundles` 引用上游摘要。完整结果包同时含研究级表格；仅授权交付所选药物的终点时，应选择审查过的报告文件。报告本身也含受试者、采样时间、给药记录及来源文件名。

示例中选中了上游三条记录中的两条。本地两名受试者有三条药效记录，分别为 0%、24% 与缺测，毒理记录为零。体外上界与预测 logP 在 `compound_review.records`，本地读数在 `readouts`，`efficacy_conclusion` 为 `not_assessed`。跨物种字段随记录保留。[示例研究](../examples/endpoint_assessment_case.py)

### AI 客户端与只读 MCP

CLI 适合代理在既定路径运行一次评价，依据退出码处理错误，再读取 JSON。MCP 适合在同一份已审查快照上反复查询。安装可选依赖后，将下列最后一条命令配置为客户端的本地 stdio 服务；在客户端配置中使用解释器和报告的绝对路径。启动者选择供该客户端读取的文件，摘要绑定具体内容。授权范围应覆盖该文件可查询的受试者、给药与外部引用。摘要用于校验内容，数据分享依据由交付方另行记录。

```powershell
python -m pip install -e ".[mcp]"
$manifest = Get-Content -Raw -Encoding utf8 -LiteralPath (Join-Path $bundle 'manifest.json') | ConvertFrom-Json
$file = $manifest.files | Where-Object role -eq 'endpoint_assessment'
$report = Join-Path $bundle $file.path
python -m pharmacoweave mcp --assessment $report --expect-sha256 $file.sha256
```

| 客户端调用 | 响应 |
|---|---|
| `describe_assessment()` | 研究、所选受试物、按状态的终点覆盖、上游来源、快照 SHA-256 和结论状态。 |
| `query_records(view="effect", offset=0, limit=25)` | 药效行及其样本。其余视图为 `toxicity`、`doses`、`compound_review`。每页 1–100 行，`next_offset=null` 时读完；页内返回同一快照摘要。 |

客户端按行 ID 和摘要引用资料。文件路径只在服务启动时指定，工具调用只查询该内存快照。TheraWeave 自己的 MCP 目前列出的视图覆盖组学证据、评估和计划，`compound-review` 由其文件 CLI 交付。两个项目可在各自环境运行。本次协议测试使用官方 Python SDK 1.26.0。[PharmacoWeave stdio 实现](../src/pharmacoweave/mcp_server.py) · [TheraWeave 已登记视图](../../TheraWeave/src/theraweave/archive_query.py) · [SDK 版本说明](https://pypi.org/project/mcp/1.26.0/)

### 药理结果回流

当前可交付结果包内的 `evidence/pharmacology_evidence.json` 和相应诊断。新报告可用于核对受试物、观测与上游假设。设计中的正式反馈应另外绑定 TheraWeave 审查过的计划 ID 与版本、PharmacoWeave 运行和清单摘要、主要终点、对照/时间窗、估计值及区间、QC、未测或不可估的理由和审核者。重复接收相同内容按摘要识别，修订产生新记录。由上游显式接收并应用预设判据后，才更新计划内的状态；本次实现到文件交付和只读查询为止。[正式研究的交接条件](development-plan.md#76-正式药效评价所需的研究设计)

## 可以附带的内容

| 来源 | 示例 | 结果 |
|---|---|---|
| TheraWeave | `theraweave_predicted_admet.json` | 预测清除率进入 `external_evidence`，观测表和化合物表不变 |
| OmicsWeave | `omics_flux.json` | 通量估计作为证据引用 |
| EphysWeave | `ephys_endpoint.json` | 读出终点和 2.5 ms 同步误差，不改剂量时钟 |

附带使用：

```python
study = study.attach_candidates("examples/cross_project_demo/theraweave_predicted_admet.json")
```

通用附件保存在返回的研究对象的 `external_evidence`，可随该对象的 `export_bundle` 写入证据文件。规范研究目录的表格写出器目前只写研究表和原始来源清单。使用此入口时应保管原交换文件，重新加载研究目录后按需重新附带。

## PharmacologyEvidence 往返

`pharmacoweave.integrations.evidence_from_nca` 把可报告的 NCA 参数写成 `evidence_type=estimated`。外推比例超过报告上限时不写出 AUC∞。`evidence_from_emax` 把 Emax 和 EC50 写成 estimated，把曲线上的效应写成 predicted。`evidence_from_adme` 使用 `permeability`、`microsomal_clearance` 或 `hepatocyte_clearance`，不用 `clearance`。未测量的体外行不产生数值证据。`evidence_from_tox` 的适用范围写明这不是临床给药建议。

`round_trip_exchange` 把交换文件转成 JSON 再读回。预测清除率不会变成 estimated 或 observed。`promote_to_observation` 仍然一律拒绝。

## 会被拒绝的内容

- 把 OmicsWeave 通量标成 `measurement_type=concentration`（`omics_mislabeled_concentration.json`）。
- 证据交换中的实测浓度。实测浓度来自研究观测表。
- TheraWeave 提供的 observed 或 estimated PK。
- 预测、文献或假设使用 `qc_status=accepted`。
- 缺少 `sync_error_ms` 或 `timebase_id` 的电生理终点（`ephys_missing_sync.json`）。程序不会在时钟基准缺失时插值。
- 把任意证据记录提升为 `Observation`。
- PharmacoWeave 证据缺少 `derived_from`。
- 把预测效应写成 `EffectObservation`。

## 身份

`identity_map` 记录 `source_project`、`source_study_id`、`source_subject_id`、`canonical_subject_id`、`match_method` 和 `review_status`。

合成例子里，`EW-RAT-A` 经 `synthetic_protocol` 审核后对应 `SUBJ-01`。这条链接存在，是因为方案写明了对应关系。文本相同不会自动生成链接。未审核链接在 research 模式下是警告，在 strict 模式下是错误。

结果包里的 `evidence/cross_project_links.json` 记录受试者映射的审核状态。化合物的外部引用另外保存在终点评价报告中。

## 其他引擎

`supported_backends()` 返回 `pharmacoweave-analytical`。该后端是本包解析模拟器的 MIT 子进程，交换 JSON 并记录引擎版本、许可证和请求 SHA-256。`describe_engine("nlmixr2")` 与 `describe_engine("pk-sim")` 记录 copyleft 许可证。`run_backend("nlmixr2")` 和 `run_backend("pk-sim")` 拒绝执行，并且不会导入或启动这两个引擎。`run_caller_engine` 是另一条路径：调用方同时给出可执行文件、版本和许可证文本时才启动该文件，并记录文件哈希。这条路径不把 nlmixr2 或 PK-Sim 写进依赖。
