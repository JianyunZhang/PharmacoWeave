# A375 原始孔板及跨日期重复性

原始文件取自 CancerRxGene 发布的 `gdscIC50` 真实数据示例，固定提交为 `34d842254a33bd04f318449969ff9976237c9295`。 `gdsc_example.rda` 的 SHA-256 为 `40bc65d4fd9cd61bb8c0faf5fa60ee32a05fccce7eb441cc74e3ed37666ef10a`。列定义给出微摩尔浓度、以天计的实验时长、孔位置、读数及对照标签。[原始 RData](https://github.com/CancerRxGene/gdscIC50/blob/34d842254a33bd04f318449969ff9976237c9295/data/gdsc_example.rda) · [原始表字段及对照定义](https://github.com/CancerRxGene/gdscIC50/blob/34d842254a33bd04f318449969ff9976237c9295/vignettes/gdsc_raw_data_format.Rmd)

本例按元数据固定 GDSC_SA、A375、DRUGSET_ID 159、Glo、播种密度 150、处理 4 天，纳入满足这些条件的全部板和四个单药 ID。保留原始位置、读数、`SOURCE_RDA_ROW`、时间标签及同一板上其他处理。读入时逐个 BARCODE 核对条件和孔位置，选取目标单药标签、PC-1 阳性处理和 NC-1 溶媒对照。板归属于对应制板日期，同日多板在同一浓度内合并。这个归组可以回查到 DATE_CREATED，源数据未提供独立细胞制备批号。

```powershell
python examples/data/gdsc_a375/prepare.py results/roadmap-extension-20261210/gdsc_example.rda results/gdsc-a375
pharmacoweave fit-gdsc results/gdsc-a375/gdsc_a375_raw.csv --design results/gdsc-a375/design-1003.json
```

准备脚本使用 pandas、NumPy 和 rdata 1.0.0，仅读取 RData 时需要 rdata。正式 `fit-gdsc` 接受 CSV。原项目示范流程亦可选板内背景孔 B 作为归一化端点，并会裁剪响应。这次以 PC-1 作为阳性处理，保留越过 0% 或 100% 的响应并按各日期拟合相对 IC50。数值属于已声明的方法。

| GDSC 药物 ID | 可估日期 / 总日期 | 可估日期的 IC50 几何均值（µM） | 几何标准差（倍） |
|---|---:|---:|---:|
| 1003 | 3 / 6 | 0.004521 | 1.578 |
| 1032 | 0 / 6 | — | — |
| 1036 | 3 / 6 | 0.569429 | 1.515 |
| 1060 | 3 / 6 | 0.005780 | 1.220 |

13 块板中 6 块通过预先指定的 Z′ 阈值 0.5。每个药物分析含对应的原始目标孔和对照孔，多个药物使用同一块板的对照。在 JSON 中可沿药物、日期、BARCODE、POSITION 回查读数、每个浓度的中位数和拟合状态。`check_repeatability.py` 从 CSV 独立计算板级 Z′ 和各浓度中位数，使用不同参数化的四参数曲线核对合格点估计。
