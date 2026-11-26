# 土壤遥感入门 · 第 1 周（本地版）

复刻 Google Earth Engine 版本的练习：**Sentinel-2 影像 → 云量筛选 → 去云 → 中值合成 → 真彩色 / 假彩色 / BSI 裸土指数**。

完全本地运行，不需要 Google 账号、不需要 Earth Engine、不需要翻墙。核心依赖只有 `rasterio`、`numpy`、`matplotlib`。

---

## 一、这个练习在做什么

原始 GEE 代码做的事：

```javascript
collection.filterDate(...).filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 20))
collection.map(maskClouds).median()
```

本仓库用本地 Python 做了同一件事：

| GEE 中的步骤 | 本地实现 |
|---|---|
| `filter(cloud < 20)` | 解析 `MTD_MSIL2A.xml` 中的 `Cloud_Coverage_Assessment`，过滤 >20% 的影像 |
| `maskSCL()` | 读取 `SCL_20m` 波段，掩掉云影/云/卷云/雪/无数据 |
| `collection.median()` | 多景波段堆叠后 `np.nanmedian`，跳过被掩膜的像元 |
| `Map.addLayer(真彩色)` | `B04/B03/B02` 百分位拉伸 → `true_color.png` |
| `Map.addLayer(假彩色)` | `B08/B04/B03` → `false_color.png` |
| `BSI` | `(B11+B04-B08-B02)/(B11+B04+B08+B02)` → `bsi.png` |

BSI 值越大越像裸土；植被通常为负值。

---

## 二、去哪里下载影像（国内可访问）

### 推荐：地理空间数据云（中科院，中文界面，免费）

网址：<https://www.gscloud.cn/>

1. 注册账号（免费，需审核，学生身份正常通过）。
2. 顶部菜单进入 **数据资源 → 高级检索**。
3. 检索条件：
   - **数据集**：`Sentinel-2`
   - **空间位置**：行政区 → 省 → 市 / 区县（例如江苏省 南京市）；也可以在地图上画矩形
   - **时间范围**：江苏建议选裸土较多的时段，如 `2025-10-01` 至 `2025-12-31`
   - **云量**：填 `10` 或 `20`（%）
4. 点 **检索**，在结果中优先选数据标识含 **`MSIL2A`** 的条目：
   - `MSIL2A` = L2A 地表反射率产品，已做大气校正，**可直接算指数**
   - `MSIL1C` = L1C 顶层反射率，未做大气校正，不建议用于本练习
5. 点条目右侧的下载按钮，可单景下载或批量收藏打包下载（支持断点续传）。
6. 下载得到 `.zip`，**解压后**是整个 `.SAFE` 文件夹。

> 一景 Sentinel-2 L2A 约 1 GB 左右，选 3–5 景就够合成。网络慢时先下 2 景跑通流程。

### 备选渠道

- **Copernicus Data Space Ecosystem**：<https://dataspace.copernicus.eu/>，需注册并生成 Token，若网络可访问可作为全球数据补充。
- 如果你手上已有 Sentinel-2 L2A 产品（任何来源），只要目录结构符合 SAFE 标准，本脚本都能读。

---

## 三、文件怎么放

把解压后的 `.SAFE` 文件夹直接放进 `data/raw/`：

```
soil-remote-week1-local/
├── week1_local.py
├── README.md
├── requirements.txt
├── data/
│   ├── raw/                              # 把下载解压的 .SAFE 放这里
│   │   ├── S2B_MSIL2A_20251015T...SAFE/
│   │   │   ├── MTD_MSIL2A.xml
│   │   │   └── GRANULE/
│   │   │       └── L2A_.../
│   │   │           └── IMG_DATA/
│   │   │               ├── R10m/  (B02 B03 B04 B08)
│   │   │               └── R20m/  (B11 SCL)
│   │   └── S2A_MSIL2A_20251105T...SAFE/
│   └── output/                           # 运行后自动生成
│       ├── true_color.png
│       ├── false_color.png
│       ├── bsi.png
│       └── composite_and_bsi.tif         # 加 --save-tiff 时才有
```

**注意**：必须是解压后的文件夹，不要直接把 `.zip` 丢进 `data/raw/`。

波段对应关系（脚本会自动查找，不需要你手动改）：

| 用途 | 波段 | 分辨率 | 目录 |
|---|---|---|---|
| 蓝 | B02 | 10 m | R10m |
| 绿 | B03 | 10 m | R10m |
| 红 | B04 | 10 m | R10m |
| 近红外 | B08 | 10 m | R10m |
| 短波红外 | B11 | 20 m | R20m |
| 云掩膜 | SCL | 20 m | R20m |

---

## 四、运行步骤

### 1. 安装依赖

```bash
pip install -r requirements.txt
```

Windows 上 `rasterio` 有预编译包，一般直接就能装上。若安装失败，可先升级 pip：

```bash
python -m pip install --upgrade pip
```

### 2. 先用合成数据跑通（可选，推荐先做）

不用下载任何影像，验证环境和代码是否正常：

```bash
python week1_local.py --demo
```

会生成 4 景模拟数据，其中 1 景云量 25% 会被自动筛掉，1 景含云会被去云处理。正常结束时会在 `data/output/` 下看到三张图。

### 3. 用真实影像运行

```bash
python week1_local.py --data-dir ./data/raw --out-dir ./data/output
```

常用可调参数：

```bash
# 云量阈值改为 10%
python week1_local.py --data-dir ./data/raw --out-dir ./data/output --max-cloud 10

# 影像太大/内存不够时，加大降采样倍率（10m -> 约 80m）
python week1_local.py --data-dir ./data/raw --out-dir ./data/output --scale 8

# 额外输出带坐标的 GeoTIFF，可在 QGIS 里打开
python week1_local.py --data-dir ./data/raw --out-dir ./data/output --save-tiff

# 若你下载的产品像素值带 -1000 偏移（少数平台），加 --offset 1000
python week1_local.py --data-dir ./data/raw --out-dir ./data/output --offset 1000
```

参数说明：

| 参数 | 默认值 | 含义 |
|---|---|---|
| `--data-dir` | `./data/raw` | `.SAFE` 产品目录 |
| `--out-dir` | `./data/output` | 输出目录 |
| `--max-cloud` | `20` | 云量上限（%） |
| `--scale` | `4` | 降采样倍率，越大越快越粗 |
| `--offset` | `0` | DN 偏移量 |
| `--demo` | 关闭 | 使用合成数据 |
| `--save-tiff` | 关闭 | 输出 GeoTIFF |

---

## 五、输出怎么看

- **`true_color.png`**：B4/B3/B2，接近人眼看到的颜色。找颜色浅、偏灰白的裸土。
- **`false_color.png`**：B8/B4/B3，植被呈红色，裸土偏灰白。看红色区域如何与裸土混杂。
- **`bsi.png`**：棕色调，越亮越像裸土。对照前两张图，找对不上的地方。

合成过程中，被云覆盖的像元是 NaN，多景中值会跳过它们——这就是 GEE `median()` 的本地等价实现。

---

## 六、这一周的作业（三个观察问题）

不需要写代码，看图回答，然后发给我，就能接第 2 周：

1. 哪几块地看起来是裸土？是整片均匀，还是斑驳混杂？
2. 真彩色里"颜色浅"的地方，在 BSI 图上也亮吗？有没有对不上的地方？
3. 假彩色里发红的是什么？为什么会和裸土混在一起？

第 3 问就是第 2 周的入口：植被覆盖、秸秆残留会让土壤光谱"说谎"，这正是土壤遥感最有意思的地方。

---

## 七、常见问题

**Q：提示"没有找到 Sentinel-2 产品目录"**
A：检查是否把解压后的 `.SAFE` 文件夹放进 `data/raw/`，而不是 `.zip`。目录里应能看到 `GRANULE` 文件夹。

**Q：提示"找不到波段 B04"**
A：国内平台重新打包时可能改变目录层级。脚本会递归搜索，仍找不到说明该产品缺波段；换一个完整下载的 L2A 产品。

**Q：影像很大，运行很慢或内存不足**
A：加大 `--scale`，例如 `--scale 8` 或 `16`。这只影响出图分辨率，不影响练习逻辑。

**Q：图全黑或全白**
A：多数是 DN 偏移问题，试试 `--offset 1000`。也可能是该区域云量过高，降低 `--max-cloud` 后重试。

**Q：SCL 去云没有生效**
A：确认下载的是 L2A 产品（标识含 `MSIL2A`）。L1C 没有 SCL 波段，脚本会报错提示。
