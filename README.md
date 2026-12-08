# 4EY7：多奈哌齐重对接与三维可视化

JLU-CP iGEM 2027 Dry Lab 技术考核 Task 1。体系为人乙酰胆碱酯酶 **4EY7 A 链**与配体 **E20 A 604（多奈哌齐）**。代码、排错、运行与材料整理使用了 Codex 辅助，具体范围见 [AI_USAGE.md](AI_USAGE.md)，第二次对话中本人提出的核查要求见 [AI_DIALOGUE.md](AI_DIALOGUE.md)。

## 结果

| 项目 | 实际结果 |
| --- | --- |
| 受体 | A 链，530 个残基、4,130 个重原子 |
| 配体 | E20，28 个重原子，pH 7.4 自动处理后形式电荷 +1 |
| 评价构象 | Vina 排名第一的构象 |
| Vina 分数 | −12.19 kcal/mol（计算评分） |
| 重原子 RMSD | **0.352501 Å**，名称映射与图对称性校正结果相同 |
| 对照标准 | 低于考核采用的 2 Å 标准，重对接成功 |
| 追加重复 | 2027–2031 五个种子，第一名均低于 2 Å，范围 0.348–0.382 Å |
| 计算方法 | 原受体坐标系，未对配体做平移、旋转拟合或结构最小化 |

完整候选构象指标在 [pose_metrics.csv](docking/pose_metrics.csv)，原始对接输出在 [poses.pdbqt](docking/poses.pdbqt)，独立 Open Babel RMSD 核对在 [obrms.log](docking/obrms.log)。本次输出了 8 个候选构象；`num_modes = 9` 是最多输出数量。

![整体结构](figures/01_overview.png)

![实验与预测叠合](figures/02_overlay.png)

![结合口袋](figures/03_pocket.png)

三张最终图均为 **2600 × 1850 px、300 dpi、白色背景**。分子几何由 PyMOL 光线追踪渲染；排版脚本仅裁去留白、等比缩放、添加图注与标签。整体图的两种表示使用同一预测构象；表面在配体附近提高透明度，方便观察口袋。完整图注见 [captions.md](figures/captions.md)。

## 交互查看与旋转动画

双击 [preview.html](preview.html) 打开完整离线结果页。页面自带 3Dmol.js、全部结构和结果图，不需要 CDN 或联网请求：

- 切换主实验全部 8 个候选，比较各自评分与 RMSD；点击表格或散点可选择构象。
- 查看当前构象 4、5、6 Å 内的残基近邻，点击残基高亮并查看最近重原子对。
- 在叠合视图中按需显示真实长度的原子位移；对应关系考虑分子图对称性，没有做拟合。
- 导出当前候选的重原子 SDF、指标 CSV、近邻 CSV、结果 JSON 与当前三维视图；查看并下载四张原图。

旧版基础预览曾在本机浏览器显示整体结构。**本次升级页面未完成浏览器交互和 WebGL 渲染验收**：此前自动浏览器访问受到策略限制。本次已核对新版的数据、3Dmol 分子解析与选择逻辑、控制引用及 JavaScript 语法。请提交者在本机手动核验视图切换、候选选择、残基高亮、旋转、表面、放大图和文件导出。

仓库中还附有直接由 PyMOL 渲染的旋转动画，便于在不运行 HTML 的情况下观察同一预测构象。动画只转动镜头，不改变分子坐标；前三张正式图仍是考核要求的高分辨率结果图。

![PyMOL 旋转动画](figures/05_rotation.gif)

## 追加验证：五个固定种子

保留原种子 2027 的结果，追加运行预先列出的 2028、2029、2030、2031。受体、配体、24 Å 搜索盒、exhaustiveness 32 和 CPU 2 保持一致；各次都评价**排名第一**的构象，不从候选中另挑最接近晶体的一项。原对接结果没有被替换。

| 种子 | 第一名 Vina / kcal·mol⁻¹ | 第一名 RMSD / Å | 低于 2 Å |
| --- | ---: | ---: | --- |
| 2027 | -12.190 | 0.352501 | 是 |
| 2028 | -12.179 | 0.379998 | 是 |
| 2029 | -12.187 | 0.364721 | 是 |
| 2030 | -12.200 | 0.348216 | 是 |
| 2031 | -12.189 | 0.381834 | 是 |

五次平均 RMSD 为 **0.365 ± 0.015 Å（样本标准差，n = 5）**，范围 0.348–0.382 Å。本次 5/5 低于 2 Å 支持当前体系的采样稳定性，不能据此估计新体系的成功率。

主实验的第二名分数为 −11.521 kcal/mol，但 RMSD 为 8.887 Å；第四名分数更不利，RMSD 却为 1.815 Å。这说明评分排序与相对晶体的几何偏差需要分别核对。保留全部候选比只展示成功构象更有助于解释结果。

![重复实验与候选对照](figures/04_validation.png)

原始数据：[固定方案](robustness/protocol.json)、[五次指标 CSV](robustness/seed_metrics.csv)、[统计汇总](robustness/summary.json)、[全部近邻 CSV](analysis/residue_neighbors.csv)。新增四次运行各自保存输入、配置、Vina 输出、RMSD 和 Open Babel 核对日志。左图特意放大到 0.32–0.41 Å，图注已标明轴范围；折线仅用于串联种子结果，不代表时间趋势。


## 复现

在已安装 Conda 的终端中，从本仓库目录执行：

```bash
conda env create -f environment.yml
conda activate igem-drylab-2027
python prep/run_pipeline.py
```

脚本默认将新结果写入本仓库相应文件，运行前可另存当前目录。命令会依次准备结构、运行 Vina、计算 RMSD、执行四个追加种子、计算统计、执行三份 PML 场景、排版图像、生成旋转动画、构建三维预览并检查材料。

已有对接结果时，可只重新生成图与预览：

```bash
python prep/run_pipeline.py --figures-only
```

各步骤也可分别运行：

```bash
python prep/prepare.py
vina --config docking/vina_config.txt > docking/vina.log 2>&1
python prep/analyze.py
python prep/robustness.py --rerun
python prep/plot_validation.py
python prep/render.py 01_overview
python prep/render.py 02_overlay
python prep/render.py 03_pocket
python prep/compose_figures.py
python prep/render_rotation.py
python prep/build_preview.py
python prep/check_artifacts.py
```

`prep/robustness.py` 默认核对输入哈希并复用已完成的追加实验。显式使用 `--rerun` 会一起更新 `robustness/` 下的四次追加结果，保留 `docking/` 中的主实验。输入或准备文件改变后，不能把旧重复结果混入新结果。

具备 Node.js 时，还可运行 `node prep/check_explorer.js`，用页面绑定的 3Dmol.js 3.0.0 检查分子解析、重原子数、键图、叠合与口袋选择及嵌入指标；该检查不启动浏览器，也不代表 WebGL 渲染通过。

`prep/render.py` 通过 PyMOL 的 Python 接口执行交付的 PML 场景。这样绕开了本机 conda-forge PyMOL 3.1.0 启动脚本导入后直接退出的问题，并检查实际生成的图片。也可在正常工作的 PyMOL 界面中，从仓库根目录用 `@pymol/01_overview.pml` 等命令执行场景。场景保存为 `.pse`，可以继续旋转查看。

本次实际使用 macOS arm64、Python 3.11、AutoDock Vina 1.2.7、Open Babel 3.2.1、PyMOL 3.1.0。版本记录在 [software_versions.json](logs/software_versions.json)。不同平台或软件构建可能产生数值小差异；复现时应报告自己的结果。

## 数据准备与参数

1. 下载 RCSB 的完整 4EY7 PDB，以及 A 链 E20 实例的 SDF。SDF 提供明确键级，坐标逐原子核对后与 PDB 配体完全一致；原始文件及来源在 `prep/raw/` 和 [sources.json](prep/sources.json)。
2. 受体只保留 A 链 `ATOM` 记录，删除水、其他链和非受体成分，包括 NAG、EDO、NO3。若同一原子有替代位置，选占有率最高者；相同占有率优先空标记、再选 A。
3. 配体保留实验构象、键连接及立体化学。Open Babel 按 pH 7.4 自动加氢并计算 Gasteiger 部分电荷。此处的质子化是建模假设。
4. 受体先由 PyMOL 读取标准残基键型并补氢，以 MOL2 保留键级，再经 Open Babel 处理质子化及部分电荷。检查全部 70 个芳香残基中已存在的芳香碳，尤其 Trp 86 与 Trp 286 各有 8 个芳香碳。处理前后受体重原子坐标不变。
5. 转换 PDBQT 时保留原子编号对应关系，并清除 Vina 不接受的 HELIX、SHEET 等 PDB 注释。受体固定，配体允许 PDBQT 所定义的扭转自由度。
6. 搜索盒中心为原配体 28 个重原子的几何中心 **(−14.108464, −43.832714, 27.669929) Å**，盒子为 **24 × 24 × 24 Å**，`exhaustiveness = 32`、`seed = 2027`、`cpu = 2`。完整配置见 [vina_config.txt](docking/vina_config.txt)。

## 考核问题

### 1. 重对接实际验证了什么？

重对接检查这套结构准备、搜索空间、采样和评分流程，能否在这个已知复合物中恢复实验观察到的结合构象。本实验使用的是已结合配体的受体结构，而且已知结合位置，因此它属于有利条件下的流程验证。较低 RMSD 支持这套设置对当前体系有效，不能直接推出它适用于所有配体、其他受体构象或未知结合位点。Vina 分数也不能直接替代真实亲和力和实验药效。

### 2. RMSD 是多少，是否成功？

排名第一构象的 28 个重原子 RMSD 为 **0.352501 Å**，低于 2 Å，因此按考核标准为成功复现。原子通过输入映射和分子图对应，考虑 4 种图对称对应，并用 Open Babel `obrms` 独立核对；没有使用 `obrms -m` 或 PyMOL `align`。Vina 结果表中的 `rmsd l.b.` 与 `rmsd u.b.` 是候选构象相对其自身最佳模式的距离，第一行的 0 不等于与晶体的 RMSD。

### 3. 哪一步较难，怎样解决？

AI 辅助准备过程中，环境安装和受体准备耗时较多：先出现未下载完整的依赖包，随后 PDB 直接转换引发芳香键识别警告，口袋中的 Trp 类型也有错误。环境通过补齐并核对包完整性解决；受体改用保留标准残基键级的 PyMOL→MOL2→Open Babel 路径，并检查芳香碳类型和重原子坐标。PDBQT 转换还出现名称丢失和多余 PDB 注释，通过保存原子映射、核对坐标和清理注释解决。初次错误准备的日志及数据保存在 `logs/initial-preparation.zip`，不作为最终结果；最终结果来自修正后的输入和固定配置。

## 结果的解释范围

- 本次覆盖一个准备后的复合物、五个固定种子的重复，没有做跨受体、跨配体或不同准备方案的比较。
- 受体保持刚性，去除了水；自动质子化和氢原子方向没有经过专门的微环境优化。
- 图中的金色虚线为 PyMOL 供受体和几何条件筛出的氢键候选。Phe 295 主链 N 与配体羰基 O 的重原子距离约 2.82 Å，不能仅凭这条距离判断相互作用强度。

## 文件入口

| 路径 | 内容 |
| --- | --- |
| `figures/` | 三张正式图、追加验证图、旋转 GIF、图注及 PyMOL 原始渲染 |
| `pymol/` | PML、场景辅助脚本、PSE、镜头与标签坐标 |
| `docking/` | 准备后的受体、配体、配置、候选构象、RMSD 与日志 |
| `robustness/` | 固定重复方案、四次追加运行、五次汇总及 CSV |
| `analysis/` | 从坐标计算的候选与残基近邻数据 |
| `prep/` | 原始结构、处理、计算、渲染、排版、页面源文件及核对脚本 |
| `AI_USAGE.md` | AI 生成范围、环境、排错和验证边界 |
| `AI_DIALOGUE.md` | 第二次对话中本人提出的核查要求与范围 |

参考：[RCSB 4EY7](https://www.rcsb.org/structure/4EY7) · [Vina 官方示例](https://autodock-vina.readthedocs.io/en/latest/docking_basic.html) · [Open Babel PDBQT 格式](https://openbabel.org/docs/FileFormats/AutoDock_PDBQT_format.html) · [PyMOL 命令参考](https://pymol.org/pymol-command-ref.html)。三维预览中使用的 3Dmol.js 许可证保留在 `preview/vendor/`。
