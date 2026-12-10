# 氟氯西林公开 PK 基准

数据来自 Gardiner SJ 等，*PLOS ONE* 13(7), e0199370 (2018)。`plasma_fasting_wide.csv` 从 S1 Dataset 工作簿 `Plasma` 工作表的空腹总浓度列提取，保留 12 位受试者的 144 对发表时间和浓度数值，改排为每人一行。原作者和出版社的数据以 CC BY 4.0 署名使用。 [论文及许可](https://doi.org/10.1371/journal.pone.0199370) · [S1 Dataset](https://doi.org/10.1371/journal.pone.0199370.s001) · [下载工作簿](https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0199370.s001)

- 工作簿 SHA-256 为 `eb6032e1cac90ff86c3cc345d839c9f78391858060741f6fd3020134dd8f6649`。CSV 的 LF 版本 SHA-256 为 `86c1b565e62f4be12cbc7a7961693b49db631db17ef43d3d3d55d02088c368dc`，结果包记录本地文件字节的实际哈希。
- 使用空腹单次口服阶段、总血浆浓度和论文给出的 LC–MS/MS 总浓度定量范围 0.20–100 mg/L。工作簿里的相对时间保留原数值，包括偏离名义采样时间的记录。绝对时间使用共同的人造 UTC 原点，作为相对时间运算坐标。
- 工作簿的 12 个零时刻数值 `0` 保留在原始值字段，映射为无可用定量值。11 个低于 0.20 mg/L 的阳性读数映射为 BLQ，原始读数仍可追溯。余下 121 个定量点参与 NCA。
- `nca_reference.json` 是从工作簿用 50 位 Decimal 独立计算的逐人参考。固定 linear-up/log-down、严格在 Tmax 后选至少三个末端点、adjusted R² 下限 0.90、AUC∞ 外推比例上限 0.20。参考体现本项目的报告规则和删失处理，论文表 1 是 PKSolver 的汇总结果。

## 本地复现

从仓库根目录运行。此案例使用研究模式，校验报告会保留 `clinical_research_use` 提示。每次使用新的输出目录。

```bash
pharmacoweave ingest --mapping examples/data/flucloxacillin_fasting/ingest_mapping.yaml --output-dir results/flucloxacillin-study --format parquet
pharmacoweave nca results/flucloxacillin-study --config configs/nca_single_dose_oral.yaml --bundle results/flucloxacillin-nca
pharmacoweave verify-bundle results/flucloxacillin-nca
python -m pytest tests/regression/test_public_flucloxacillin.py
```

离线分析使用已随仓库分发的 CSV。要独立复核提取和数值参考，可以从出版方下载工作簿后，在装有 `openpyxl` 的环境运行以下命令，并比对两个生成文件。

```bash
python examples/data/flucloxacillin_fasting/rebuild_reference.py journal.pone.0199370.s001.xlsx results/flucloxacillin-rebuilt
```

## Notebook

在仓库根目录执行 `python -m pip install -e . jupyterlab matplotlib`，用同一环境运行 `python -m jupyterlab`。打开 [氟氯西林基准 Notebook](../../flucloxacillin_fasting_nca.ipynb) 后重启内核并运行全部单元。Notebook 使用随库分发的输入，每次运行会创建新的规范研究目录和结果包。
