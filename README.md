# Copernicus Lunar Remote Sensing

**月球哥白尼撞击坑多源遥感与月壤介电性质研究**

遥感科学课程项目。基于 LROC WAC、SLDEM2015、Clementine 专题栅格及文献化学丰度，开展数据二次处理、地形定量分析与介电理论情景计算。V1 为初始研究范围，V2 为最终研究范围，保留两版用于研究窗口敏感性对照。

![V2 WAC](preview/WAC_V2.png)

## 1. 项目结构

```text
Copernicus-Lunar-Remote-Sensing/
├── run.py                  # 统一运行入口
├── verify.py               # 数值结果复现检查
├── requirements.txt        # 测试使用的依赖版本
├── .gitignore
├── scripts/                # 原阶段脚本及 V2 版本
├── data/
│   ├── raw/                # 原始输入放在这里，不上传 GitHub
│   ├── input_manifest.json # 本研究原始输入文件名、尺寸、SHA-256
│   └── literature_composition.csv  # 文献化学组成参考表
├── reference_results/      # 原研究归档的数值结果，供复现核对
├── preview/                # 代表性图表
├── verification/           # 本次复现验证记录
└── results/                # 运行后自动产生，不上传 GitHub
```

## 2. 环境安装

本项目已在 Python 3.13.5（Linux）和 `requirements.txt` 所列库版本下执行完整流程，并对30份数值结果文件进行比较，全部通过。Windows/macOS 的完整运行尚未单独测试；不同 GDAL、字体或绘图库版本可能造成微小浮点差异或图形外观差异。若中文图中文字缺失，请安装微软雅黑、黑体或 Noto Sans CJK 字体并重新运行绘图步骤。

建议 Anaconda 用户在 VS Code 终端中创建独立环境：

```bash
conda create -n copernicus python=3.13 -y
conda activate copernicus
python -m pip install -r requirements.txt
```

也可使用已经配置好兼容依赖的 Python 环境。命令应在项目根目录运行。

## 3. 原始数据准备

将下列九份文件放在 `data/raw/`。不要把新旧文件的 `(1)`、`(2)` 重复副本放在同一目录。WAC 文件允许采用匹配 `LRO_WAC*.tif` 的名称，但必须只存在一份。DEM 的扩展名为大写 `.JP2` 和 `.LBL`。

| 数据 | 本研究文件名 | 来源及获取方法 |
|---|---|---|
| WAC 303 ppd | `LRO_WAC_Mosaic_Global_303ppd_v02-subsetted(1).tif` | [NASA Moon Trek](https://trek.nasa.gov/moon/)；选择 LRO WAC Mosaic v2，使用 Subsetting 获取覆盖 V2 的 GeoTIFF。原研究文件实测范围约 31.00255°W–1.00255°W、0.99922°S–30.00001°N。 |
| SLDEM2015 512 ppd | `SLDEM2015_512_00N_30N_315_360.JP2` | [SLDEM2015 精确瓦片页面](https://imbrium.mit.edu/BROWSE/SLDEM2015/TILES/SLDEM2015_512_00N_30N_315_360.html)，[瓦片目录](https://imbrium.mit.edu/BROWSE/SLDEM2015/TILES/) |
| SLDEM2015 标签 | `SLDEM2015_512_00N_30N_315_360_JP2.LBL` | 同上，下载对应 LBL。 |
| FeO V1 | `Clem_UVVIS_FeO_Clr_Global_152ppd_Copernicus.tif` | 原研究的 Clementine 152 ppd 专题产品裁剪结果。 |
| TiO₂ V1 | `Clem_UVVIS_TiO2_Clr_Global_152ppd_Copernicus.tif` | 同上 |
| OMAT V1 | `Clem_UVVIS_OpticalMaturity_Gray_Global_152ppd_Copernicus.tif` | 同上 |
| FeO V2 | `Clem_UVVIS_FeO_Clr_Global_152ppd_Copernicus_V2.tif` | 同上 |
| TiO₂ V2 | `Clem_UVVIS_TiO2_Clr_Global_152ppd_Copernicus_V2.tif` | 同上 |
| OMAT V2 | `Clem_UVVIS_OpticalMaturity_Gray_Global_152ppd_Copernicus_V2.tif` | 同上 |

六份原研究裁剪后的 Clementine TIFF 可由另行提供的本地输入压缩包取得，或使用本人保留的原数据。若只有全球原始 `Clem_UVVIS_FeO_Clr_Global_152ppd.tif`、`Clem_UVVIS_TiO2_Clr_Global_152ppd.tif` 和 `Clem_UVVIS_OpticalMaturity_Gray_Global_152ppd.tif`，也可将其放在 `data/raw/`：步骤1会尝试调用两版裁剪脚本生成缺失文件。原全球 TIFF 的自动裁剪路径在此次复现中未重跑，因为本次使用已核验的裁剪成果。Clementine 数据背景见 [LPI Clementine Mission Data](https://www.lpi.usra.edu/lunar/missions/clementine/data/)；此次未重新确认三种完全匹配的 152 ppd 全球专题文件的直接下载链接，不可用其他分辨率的色阶产品代替。

实际输入文件字节数、范围、尺寸、SHA-256 见 `data/input_manifest.json`。哈希是对原研究文件的标识；通过相同产品重新裁剪得到的文件即使地理覆盖正确，也可能因编码方式或网格对齐而存在差异。

说明：WAC 为展示用灰度影像；Clementine 的 uint8 调色板/灰度编码尚未可靠转换为真实 FeO、TiO₂ 或 OMAT 物理量；定量介电情景使用文献数值。SLDEM2015 使用原研究标签确定的比例因子 0.5 将 DN 转为相对于参考球面的高程（m）。

## 4. 一键复现与分步运行

```bash
python run.py --all
python verify.py
```

也可逐步运行，按 1–7 顺序执行：

| 命令 | 功能 | 原研究阶段 |
|---|---|---|
| `python run.py --step 1` | 检查输入、边界、栅格尺寸、类型及运行环境；必要时尝试裁剪全球 Clementine | Stage 1 / crop |
| `python run.py --step 2` | V1/V2 空间裁剪、DEM 高程转换、共同网格重采样、球面距离与 A–D 分区 | Stage 2 / 7 |
| `python run.py --step 3` | 原生 DEM 东西向、南北向及综合坡度、径向与区域统计、中心剖面 | Stage 3 / 7 |
| `python run.py --step 4` | 360 方位角形貌估算、方向统计、化学编码检查、等损耗情景 | Stage 5B / 7 |
| `python run.py --step 5` | 一般介电模型参数扫描、颗粒密度敏感性分析 | Stage 4 |
| `python run.py --step 6` | 文献化学数据、FeO 双端元质量混合、区域介电情景 | Stage 5C |
| `python run.py --step 7` | 综合表格、模型对比、V1/V2 窗口敏感性与对比图 | Stage 5 / 7 |

步骤4保留原 Stage 5B 内的等损耗计算，因此不必在步骤5重复计算。步骤5、6的数学模型独立于遥感栅格，若只复现模型可分别运行。步骤2会再次检查输入数据。步骤3和4依赖前面的栅格结果，步骤7依赖步骤2、3、5等输出。

若原始数据存放在其他位置（Windows 示例）：

```bash
python run.py --all --data "D:/LunarData/Copernicus" --output "D:/CopernicusResults"
python verify.py --output "D:/CopernicusResults"
```

输入与输出目录必须彼此独立，不能互相包含。运行后程序会生成中间 GeoTIFF、CSV、JSON 及 PNG；请保留足够的磁盘空间。输出文件可重复生成；不要将需要单独保存的手工修改放在 `results/` 内。

## 5. 关键输出

V1 路径保留原 Stage 编号，V2 在 `results/Stage7/` 内；模型仅需计算一次。

| 结果 | 输出文件（相对于 results/） |
|---|---|
| V2 WAC、DEM、分区图 | `Stage7/Stage2/figures/01_WAC.png`、`02_DEM.png`、`03_zones.png` |
| V2 A–D 区域统计 | `Stage7/Stage3/data/zone_statistics.csv` |
| V2 径向统计 | `Stage7/Stage3/data/radial_statistics.csv` |
| V2 坡度及中心剖面 | `Stage7/Stage3/figures/` |
| V2 坑深、坑径及中央峰 | `Stage7/Stage5B/morphometry.json` |
| V2 四方向统计 | `Stage7/Stage5B/sector_statistics.csv` |
| 介电参数网格（4941组） | `Stage4/data/parameter_grid.csv` |
| 等损耗情景 | `Stage5B/iso_loss.csv`（V2 中也有同一结果） |
| 文献情景（366组） | `Stage5C/scenarios.csv` |
| 混合模型及代表情景 | `Stage5C/mixing.csv`、`baseline.csv` |
| V1/V2 定量对比 | `Stage7/comparison.csv` |
| V1/V2 地图对比 | `Stage7/V1_V2_maps.png` |
| 复现验证结果 | `verification.json`（需执行 verify.py） |

## 6. 复现检查

`verify.py` 将本次运行结果与 `reference_results/` 中原研究归档数值逐文件对照。数值采用 `rtol=1e-6, atol=1e-6` 容差，非数值字段按内容比较；不比较图像像素及文件路径依赖的 metadata.csv。若出现 DIFFERENT/MISSING，请首先核对输入数据和软件版本，并查看 `results/verification.json`。本次真实输入重新计算的验证记录在 `verification/verification.json`，30/30 通过。

主要预期结果（近似值）：
- V2 B 区平均综合坡度 14.70°；坑深 3.813 km；坑缘直径 95.65 km；中央峰相对高度 1.245 km。
- V1 D 区覆盖率约99.50%；V2 约100%；D 区平均坡度差（V2−V1）约−0.00670°。
- 固定孔隙率45%、颗粒密度3.1 g/cm³，邻近雨海与北部辐射纹代表情景的损耗比值约1.69。

## 7. 方法与科学边界

V1：25°W–15°W、5°N–15°N，1516×1516；V2：26°W–14°W、4°N–16°N，1819×1819。中心20.08°W、9.62°N，参考撞击坑半径48.035 km，月球参考球半径1737.4 km。距离使用大圆距离，面积权重按纬度余弦计算；DEM 使用原生网格有限差分，坡度再进行平均重采样。分区 A–D 是统计分区，不是独立地质单元。坑缘在0.8–1.15R搜索；形貌是算法估算。

介电模型使用 `rho_b=(1-phi)*rho_g`、`epsilon_real=1.919**rho_b`、`tan_delta=10**(0.038*S+0.312*rho_b-3.26)`，虚部为实部与损耗角正切的乘积。S 为 FeO+TiO₂ 的 wt% 数值。Stage5C 脚本内保留原始文献组成数值作为模型输入，并生成同名 CSV；`data/literature_composition.csv` 只是便于查阅的输入参考表，不是动态配置文件。缺少实际孔隙率和雷达验证，所有介电计算均为理论情景，不是实测或区域空间反演。

## 8. 数据与参考文献

- NASA Moon Trek: https://trek.nasa.gov/moon/
- SLDEM2015: Barker et al. (2016), *Icarus*, 273, 346–355. https://doi.org/10.1016/j.icarus.2015.07.039
- Lucey et al. (2000), lunar iron and titanium abundance algorithms. https://doi.org/10.1029/1999JE001117
- Hawke et al. (2007), LPSC XXXVIII, abstract 1133. https://www.lpi.usra.edu/meetings/lpsc2007/pdf/1133.pdf
- Carrier et al. (1991), *Lunar Sourcebook*, chapter 9. https://www.lpi.usra.edu/publications/books/lunar_sourcebook/pdf/Chapter09.pdf
- Subsoil structure at the Chang’E-6 landing site revealed by in-situ Lunar Regolith Penetrating Radar (2025), equations (8)–(9). https://doi.org/10.1038/s43247-025-02631-4

## 9. GitHub 发布

推荐先将本项目压缩包解压为一份干净的发布目录，直接上传根目录中的文件和子目录（不要上传外层 ZIP 文件或整个外层目录）。在另一份本地目录中放入原始数据并复现。GitHub 网页直接拖拽上传不一定遵循 .gitignore，因此不要拖入含真实原始栅格或 `results/` 的运行目录。原始数据来源和使用条款由相应提供方规定；本项目不重分发大型原始遥感数据，也未擅自为课程材料设定开源许可。

