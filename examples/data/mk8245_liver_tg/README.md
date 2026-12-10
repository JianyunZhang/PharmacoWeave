# MK-8245 与小鼠肝甘油三酯

数据来自 Wu 等人发表于 eLife 的研究 *Amelioration of non-alcoholic fatty liver disease by targeting adhesion G protein-coupled receptor F1 (Adgrf1)*。作者以 CC BY 4.0 公开。这里抽取图 8I 两个背景相同的组，整理为逐动物 CSV，增加来源单元格和本地标识符。作者报告每组 8 只雄性小鼠。[原文](https://doi.org/10.7554/eLife.85131) · [图 8 原始资料 v2](https://cdn.elifesciences.org/articles/85131/elife-85131-fig8-data1-v2.zip) · [许可](https://creativecommons.org/licenses/by/4.0/)

| 来源项 | 对应关系 |
|---|---|
| 处理组 | 图 8I 的 MK 列，Adgrf1 背景、MK-8245 口服处理 |
| 溶媒组 | 同一背景的 AAV 列，口服抑制剂溶媒 |
| 终点 | 图 8I 肝 TG，mg/g 肝组织，数值按用于提取的肝组织质量归一化 |
| 时钟 | 图 7A 的方案 W0 至 W13，终末名义时间为 91 日。个体实际采样和末次给药时间未刊载 |
| 工作表 | `Figure 8-Source 1.xlsx` 的 `Figure 8I!B3:B10`（AAV）和 `C3:C10`（MK） |
| 独立原始载体 | `Figure 8-Source 3.pzfx` 中题为 `Figure 8I` 的表，每组八个子列 |
| 原始 ZIP SHA-256 | `cfba45196232d80995575c8fc7fdb7992c1af2ad56f72c05cb1eb9b8cc5a4886` |

`figure8i.csv` 保留 16 个数值和对应单元格，`MK-1` 等 ID 由本地按列和行生成，限于这一个终点。研究的第三组 GFP 对照另有不同的处理背景。原文未提供可核实的动物编号、笼位、配对或独立批次标签。此处按每个源值对应一只动物、两组独立的假设分析这一张表。个体给药质量、基线和原始仪器复孔没有补填。

| 组别 | 分配 / 定量 / 纳入动物数 | 组均值 |
|---|---:|---:|
| MK-8245 | 8 / 8 / 8 | 97.67875 mg/g |
| 溶媒 | 8 / 8 / 8 | 116.79375 mg/g |

预先固定本次复算的比较方向为处理减溶媒，差值为 **−19.115 mg/g**，双侧 Welch 95% 置信区间为 **[−36.18007, −2.04993] mg/g**，自由度为 10.2030163。工作表另列三组分析的 Dunnett 多重比较，按 AAV 减 MK 方向报告均值差 19.12。本例验收的是对所选两组读数的独立重算。该终点和比较是为回顾性基准选定的。

从仓库根目录运行下列命令。独立脚本需要 SciPy，使用标准库读取 Prism XML，核对上游 ZIP 摘要、逐字重建的 CSV 文本，再通过 `scipy.stats.ttest_ind(equal_var=False)` 和 `confidence_interval()` 复算。生产实现使用各组样本方差、Welch–Satterthwaite 自由度与 t 分位数。

```powershell
python examples/data/mk8245_liver_tg/check_source.py results/elife-85131-fig8-data1-v2.zip
```

研究 CLI、输入表映射及结果包检查的命令见路线图。[复现对照药效](../../../docs/experimental-pharmacology-and-schrodinger-roadmap.md#复现对照药效)
