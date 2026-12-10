# 结构证据的离线导入

三份配置分别对应一种实际导出。读取器按原始字节计算 SHA-256，配置可钉住所用文件。每个来源 ID 的本地材料映射均有明确范围。

| 来源 | 实际输入和解释 |
|---|---|
| Schrödinger 公开 FEP+ 21-4 基准 | 随仓库提供 JACS 系列 CDK2 的边表、配体表和原许可证。原始边保持 Lig 1 → Lig 2 的方向。Bennett 与循环闭合校正值、标准误和实验参考分别保存。配体表的预测整体偏移已用同组实验均值校准。跨图的绝对偏移和共享配体的边不能作为独立重复。不同构象／质子化态需要显式身份映射。[上游说明](https://github.com/schrodinger/public_binding_free_energy_benchmark/blob/a65d86b782a678c75388566ce00446e45283ee63/21_4_results/README.md) · [上游许可证](fep-license.txt) |
| PahP 的 Glide 2026-1 build 136 导出 | 使用 `glide_dock_lib.sdf` 中的 V3000 结构、标题、`r_i_docking_score` 和 `r_i_glide_gscore`，保留全部 32 个姿势。上游日志载明构建版本，`glide_dock.csv` 可按标题和分数集合交叉核对。评分保持 Glide 的原有含义。[固定版本原始目录](https://github.com/Raminyazdani/igem-saarland-2026-docking-comparison/tree/2b5050184726885839b9d01e596e1164815a4fd0/tools/glide/outputs) |
| Desmond 的 ATP 轨迹分析表 | `PL_RMSD.dat` 的第 0 至 1000 帧、蛋白和配体在不同对齐方式下的 RMSD 均保留，单位为 Å。按同一运行配置从 0 ps 起每 1,000 ps 输出一帧，范围与帧数吻合。缺少时钟登记时只输出帧序号。上游表未给出软件构建版本，配置保留 null。[固定版本表](https://github.com/Menzisk/ANT-MDS-Database/blob/03a64596e99d7176e8feb177703c4b9231901138/AbANT/ATP/analysis/SID/PL_RMSD.dat) · [同一运行的时钟配置](https://github.com/Menzisk/ANT-MDS-Database/blob/03a64596e99d7176e8feb177703c4b9231901138/AbANT/ATP/configs/desmond_md_job_AbANT_ATP-out.cfg) |

```powershell
$p = 'examples/data/structural_exports'
pharmacoweave import-structure "$p/fep-cdk2-edges.csv" --design "$p/fep.json" --ligands "$p/fep-cdk2-nodes.csv"
pharmacoweave import-structure results/roadmap-extension-20261210/glide_dock_lib.sdf --design "$p/glide.json"
pharmacoweave import-structure results/roadmap-extension-20261210/PL_RMSD.dat --design "$p/desmond.json"
```

Glide 和 Desmond 命令中的路径是本次验收下载位置，其他工作区可从上游固定版本取得相同文件。结果中的 `sources` 记录实际读取的文件摘要。FEP+ 的两个 CSV 摘要、Glide SDF 摘要和 Desmond DAT 摘要也分别写入配置。关联药理研究时使用本地受试物注册 ID。导出文件中未映射的身份保留待核对。
