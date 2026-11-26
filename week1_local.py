#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
第 1 周：土壤遥感"看得见" —— 本地版
============================================================
复刻 Google Earth Engine 版本的处理链条，但完全在本地运行：
    1. 扫描 Sentinel-2 L2A 产品目录（.SAFE）
    2. 读取产品元数据中的云量，筛选云量 < 20% 的影像
    3. 用 SCL 场景分类波段做云/云影/卷云/雪掩膜
    4. 多景影像按像元取中值，合成一张无云底图（median composite）
    5. 输出真彩色、假彩色、BSI 裸土指数三张图

不需要 Google 账号、不需要 Earth Engine、不需要翻墙。
数据推荐从"地理空间数据云"(www.gscloud.cn) 下载，详见 README.md。

用法：
    pip install -r requirements.txt
    python week1_local.py --demo                      # 合成数据快速体验
    python week1_local.py --data-dir ./data/raw --out-dir ./data/output

波段对照（Sentinel-2 L2A）：
    B02 蓝 10m / B03 绿 10m / B04 红 10m / B08 近红外 10m
    B11 短波红外 20m / SCL 场景分类 20m（用于去云）

BSI（裸土指数，Bare Soil Index）公式：
    BSI = (SWIR1 + RED - NIR - BLUE) / (SWIR1 + RED + NIR + BLUE)
    = (B11 + B04 - B08 - B02) / (B11 + B04 + B08 + B02)
    值越大越像裸土；植被通常为负值。
"""

from __future__ import annotations

import argparse
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import rasterio
from rasterio import Affine
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
from rasterio.warp import Resampling

import matplotlib

matplotlib.use("Agg")  # 无图形界面也能保存图片
import matplotlib.pyplot as plt  # noqa: E402


# SCL 中需要掩掉的类别：
# 0 无数据, 1 饱和/缺陷, 3 云影, 8 高概率云, 9 高云, 10 薄卷云, 11 冰雪
BAD_SCL = {0, 1, 3, 8, 9, 10, 11}

# 需要读取的波段及其常见分辨率
NEEDED_BANDS = (
    ("B02", "10m"),
    ("B03", "10m"),
    ("B04", "10m"),
    ("B08", "10m"),
    ("B11", "20m"),
    ("SCL", "20m"),
)


# ---------------------------------------------------------------------------
# 1. 产品发现与元数据解析
# ---------------------------------------------------------------------------
def discover_products(raw_dir: Path) -> list[Path]:
    """找出 data/raw 下所有 Sentinel-2 产品目录。

    兼容两种常见摆放方式：
      a) 直接把解压后的 .SAFE 文件夹放进 raw_dir
      b) raw_dir 里再套一层日期/年份目录
    """
    raw_dir = Path(raw_dir)
    if not raw_dir.exists():
        return []

    products = [
        p for p in raw_dir.iterdir()
        if p.is_dir() and (p.name.upper().endswith(".SAFE") or (p / "GRANULE").exists())
    ]
    if not products:
        # 递归找一层，兼容套目录的情况
        products = sorted(p for p in raw_dir.rglob("*.SAFE") if p.is_dir())
    return sorted(products)


def read_cloud_coverage(product_dir: Path) -> float | None:
    """从 MTD_MSIL2A.xml / MTD_MSIL1C.xml 读取 Cloud_Coverage_Assessment（%）。

    读不到时返回 None，表示云量未知（脚本会保留该景并给出提示）。
    """
    for xml_name in ("MTD_MSIL2A.xml", "MTD_MSIL1C.xml"):
        for xml_path in Path(product_dir).rglob(xml_name):
            try:
                root = ET.parse(xml_path).getroot()
                for elem in root.iter():
                    tag = elem.tag.rsplit("}", 1)[-1]
                    if tag == "Cloud_Coverage_Assessment" and elem.text:
                        return float(elem.text)
            except (ET.ParseError, OSError, ValueError):
                continue
    return None


def find_band(product_dir: Path, code: str, prefer_res: str = "10m") -> Path | None:
    """在产品目录内递归查找某个波段文件。

    Sentinel-2 L2A 文件名通常形如：
        T50SPB_20230705T024531_B04_10m.jp2
        T50SPB_20230705T024531_B11_20m.jp2
        T50SPB_20230705T024531_SCL_20m.jp2
    也兼容国内平台重新打包后改名为 .tif 的情况。
    """
    product_dir = Path(product_dir)
    for res in (prefer_res, "20m", "10m", "60m"):
        for path in product_dir.rglob(f"*_{code}_{res}.*"):
            if path.suffix.lower() in (".jp2", ".tif", ".tiff"):
                return path
    # 兜底：不限制分辨率
    for path in product_dir.rglob(f"*_{code}_*.*"):
        if path.suffix.lower() in (".jp2", ".tif", ".tiff"):
            return path
    return None


# ---------------------------------------------------------------------------
# 2. 栅格读取、对齐与去云
# ---------------------------------------------------------------------------
def read_on_grid(path: Path, ref: dict | None, scale: int,
                 resampling: Resampling) -> tuple[np.ndarray, dict]:
    """把一个波段读到统一网格上。

    ref 为 None 时：按 scale 降采样（例如 10m → 40m），并以该网格作为参考；
    ref 不为 None 时：用 WarpedVRT 把当前波段重采样/对齐到参考网格。

    降采样的意义：一景 Sentinel-2 10m 影像约 11000×11000 像元，
    直接读入内存会很大；scale=4 后约 2750×2750，足够看清地块且跑得快。
    """
    with rasterio.open(path) as src:
        if ref is None:
            height = max(1, round(src.height / scale))
            width = max(1, round(src.width / scale))
            arr = src.read(1, out_shape=(height, width), resampling=resampling)
            new_ref = {
                "transform": src.transform * Affine.scale(src.width / width, src.height / height),
                "crs": src.crs,
                "shape": (height, width),
            }
            return arr.astype("float32"), new_ref

        with WarpedVRT(
            src,
            crs=ref["crs"],
            transform=ref["transform"],
            width=ref["shape"][1],
            height=ref["shape"][0],
            resampling=resampling,
        ) as vrt:
            arr = vrt.read(1)
        return arr.astype("float32"), ref


def process_product(product_dir: Path, ref: dict | None, scale: int,
                    offset: float) -> tuple[dict, dict]:
    """读取一景影像：取波段 → 对齐 → SCL 去云 → DN 转反射率。

    返回的 dict 里，被云/云影/无数据覆盖的像元为 NaN。
    NaN 是后续中值合成的关键：np.nanmedian 会跳过它们。
    """
    bands: dict[str, np.ndarray] = {}
    for code, default_res in NEEDED_BANDS:
        path = find_band(product_dir, code, default_res)
        if path is None:
            raise FileNotFoundError(f"{product_dir.name} 中找不到波段 {code}")
        # SCL 是类别数据，必须用最近邻；连续波段用双线性
        resampling = Resampling.nearest if code == "SCL" else Resampling.bilinear
        arr, ref = read_on_grid(path, ref, scale, resampling)
        bands[code] = arr

    scl = bands.pop("SCL")
    valid = ~np.isin(scl, list(BAD_SCL))

    # L2A 像素值通常是反射率 ×10000。offset 默认为 0；
    # 若所用产品带 -1000 的 BOA 偏移，运行时加 --offset 1000。
    for code in bands:
        refl = (bands[code] - offset) / 10000.0
        bands[code] = np.where(valid, refl, np.nan)

    return bands, ref


def median_composite(stacks: list[dict]) -> dict:
    """多景影像按像元取中值，得到无云合成底图。

    这正是 GEE 里 collection.median() 的本地等价实现：
    某像元若在多景中有云，只有少数景为 NaN；中值会取到无云的观测值。
    """
    result = {}
    for code in stacks[0]:
        result[code] = np.nanmedian(
            np.stack([s[code] for s in stacks], axis=0), axis=0
        )
    return result


# ---------------------------------------------------------------------------
# 3. 指数计算与出图
# ---------------------------------------------------------------------------
def calc_bsi(composite: dict) -> np.ndarray:
    """计算 BSI 裸土指数。"""
    swir1 = composite["B11"]
    red = composite["B04"]
    nir = composite["B08"]
    blue = composite["B02"]
    denominator = swir1 + red + nir + blue
    with np.errstate(divide="ignore", invalid="ignore"):
        bsi = (swir1 + red - nir - blue) / denominator
    return np.where(np.isfinite(denominator) & (np.abs(denominator) > 1e-6), bsi, np.nan)


def rgb_image(composite: dict, band_order: tuple[str, str, str],
              lo: float = 2, hi: float = 98) -> np.ndarray:
    """把三个波段组合成 8 位 RGB，并做 2%–98% 百分位拉伸。

    三波段共用一套拉伸范围，避免颜色比例被各自拉伸破坏。
    """
    stack = np.stack([composite[b] for b in band_order], axis=-1)
    finite = stack[np.isfinite(stack).all(axis=-1)]
    if finite.size == 0:
        return np.zeros((*stack.shape[:2], 3), dtype=np.uint8)
    vmin, vmax = np.percentile(finite, [lo, hi])
    if vmax <= vmin:
        vmax = vmin + 1e-6
    stretched = np.clip((stack - vmin) / (vmax - vmin), 0, 1)
    out = np.zeros_like(stretched, dtype=np.uint8)
    out[np.isfinite(stack).all(axis=-1)] = (stretched[np.isfinite(stack).all(axis=-1)] * 255).astype(np.uint8)
    return out


def save_rgb(rgb: np.ndarray, title: str, path: Path) -> None:
    """保存一张不带坐标轴的索引图。"""
    fig, ax = plt.subplots(figsize=(8, 8))
    ax.imshow(rgb)
    ax.set_title(title, fontsize=13)
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  已输出: {path}")


def save_bsi(bsi: np.ndarray, path: Path) -> None:
    """用棕色渐变绘制 BSI：越亮越像裸土。"""
    fig, ax = plt.subplots(figsize=(8, 8))
    im = ax.imshow(bsi, cmap="YlOrBr", vmin=-0.2, vmax=0.4)
    ax.set_title("BSI bare soil index (brighter = more bare soil)", fontsize=13)
    ax.axis("off")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="BSI")
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  已输出: {path}")


def save_geotiff(composite: dict, bsi: np.ndarray, ref: dict, out_dir: Path) -> None:
    """可选：把 BSI 和合成反射率保存为带坐标的 GeoTIFF，便于后续在 QGIS 中打开。"""
    height, width = ref["shape"]
    profile = {
        "driver": "GTiff",
        "height": height,
        "width": width,
        "count": 4,
        "dtype": "float32",
        "crs": ref["crs"],
        "transform": ref["transform"],
        "nodata": np.nan,
    }
    with rasterio.open(out_dir / "composite_and_bsi.tif", "w", **profile) as dst:
        dst.write(bsi.astype("float32"), 1)
        dst.write(composite["B04"].astype("float32"), 2)
        dst.write(composite["B08"].astype("float32"), 3)
        dst.write(composite["B11"].astype("float32"), 4)
        dst.set_band_description(1, "BSI")
        dst.set_band_description(2, "B04_red")
        dst.set_band_description(3, "B08_nir")
        dst.set_band_description(4, "B11_swir1")
    print(f"  已输出: {out_dir / 'composite_and_bsi.tif'}")


# ---------------------------------------------------------------------------
# 4. 演示数据（没有真实影像时先跑通流程）
# ---------------------------------------------------------------------------
def make_demo(raw_dir: Path, n_scenes: int = 4, size: int = 256) -> None:
    """生成 4 景合成 Sentinel-2 风格数据（含云），用于验证代码能跑通。

    地物分四类：裸土、植被、水体、建筑；其中第 3 景人为加云。
    真实练习请删掉 demo 数据，改用从地理空间数据云下载的 L2A 产品。
    """
    raw_dir = Path(raw_dir)
    np.random.seed(42)  # 固定随机种子，保证每次生成的演示数据一致

    # 四类地物的反射率（蓝/绿/红/近红外/短波红外）
    signatures = {
        "bare":   np.array([0.05, 0.09, 0.13, 0.22, 0.32]),
        "veg":    np.array([0.03, 0.06, 0.04, 0.35, 0.15]),
        "water":  np.array([0.08, 0.07, 0.03, 0.01, 0.005]),
        "urban":  np.array([0.12, 0.14, 0.16, 0.18, 0.25]),
    }
    yy, xx = np.mgrid[0:size, 0:size]
    labels = np.full((size, size), "urban", dtype=object)
    labels[yy < size // 2] = "bare"
    labels[xx >= size // 2] = "veg"
    labels[(yy < size // 2) & (xx >= size // 2)] = "water"
    scl_base = np.vectorize({"bare": 5, "veg": 4, "water": 6, "urban": 5}.get)(labels)

    clouds = [5.0, 12.0, 25.0, 8.0]  # 第 3 景云量 25%，会被 --max-cloud 20 筛掉

    for idx in range(n_scenes):
        prod = raw_dir / f"DEMO_S2_MSIL2A_{idx:02d}.SAFE"
        granule = prod / "GRANULE" / "L2A_DEMO" / "IMG_DATA"
        (granule / "R10m").mkdir(parents=True, exist_ok=True)
        (granule / "R20m").mkdir(parents=True, exist_ok=True)

        scl = scl_base.copy()
        if idx == 1:
            # 第 2 景右上角加一片云（云量仍低于阈值，用来验证去云效果）
            cloud_mask = (yy < size // 3) & (xx > size // 2)
            scl[cloud_mask] = 9

        for code, res in NEEDED_BANDS:
            if code == "SCL":
                arr = scl.astype("uint16")
                half = size // 2
                arr = arr[::2, ::2]
                dtype, nodata, transform = "uint16", 0, from_origin(500000, 3500000, 20, 20)
                folder = granule / "R20m"
            else:
                band_index = [c for c, _ in NEEDED_BANDS].index(code)
                base = np.zeros((size, size), dtype="float32")
                for name, value in signatures.items():
                    base[labels == name] = value[band_index]
                base += np.random.normal(0, 0.004, size=(size, size)).astype("float32")
                if idx == 1:
                    base[(yy < size // 3) & (xx > size // 2)] = 0.8
                arr = np.clip(base * 10000, 0, 10000).astype("uint16")
                dtype, nodata, transform = "uint16", 0, from_origin(500000, 3500000, 10, 10)
                folder = granule / "R10m"

            path = folder / f"DEMO_{code}_{res}.tif"
            with rasterio.open(
                path, "w", driver="GTiff", height=arr.shape[0], width=arr.shape[1],
                count=1, dtype=dtype, crs="EPSG:32650", transform=transform, nodata=nodata,
            ) as dst:
                dst.write(arr, 1)

        # 写一份最小元数据，供云量筛选使用
        (prod / "MTD_MSIL2A.xml").write_text(
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            "<Product_Info><Query_Options>"
            f"<Cloud_Coverage_Assessment>{clouds[idx]}</Cloud_Coverage_Assessment>"
            "</Query_Options></Product_Info>\n",
            encoding="utf-8",
        )
    print(f"演示数据已生成: {raw_dir}（{n_scenes} 景，其中 1 景云量 25% 会被筛掉）")


# ---------------------------------------------------------------------------
# 5. 主流程
# ---------------------------------------------------------------------------
def main() -> int:
    parser = argparse.ArgumentParser(
        description="本地版土壤遥感第 1 周：Sentinel-2 去云 + 中值合成 + 真/假彩色 + BSI"
    )
    parser.add_argument("--data-dir", default="./data/raw", help="Sentinel-2 .SAFE 产品所在目录")
    parser.add_argument("--out-dir", default="./data/output", help="图片输出目录")
    parser.add_argument("--max-cloud", type=float, default=20.0, help="云量上限（%%），默认 20")
    parser.add_argument("--scale", type=int, default=4, help="降采样倍率，默认 4（越大越快、越粗）")
    parser.add_argument("--offset", type=float, default=0.0,
                        help="DN 偏移量，默认 0；若产品带 -1000 偏移则填 1000")
    parser.add_argument("--demo", action="store_true", help="用合成数据跑通流程（无需下载影像）")
    parser.add_argument("--save-tiff", action="store_true", help="额外输出带坐标的 GeoTIFF")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.demo:
        raw_dir = out_dir / "demo_raw"
        make_demo(raw_dir)
        args.data_dir = str(raw_dir)

    products = discover_products(Path(args.data_dir))
    if not products:
        print(f"错误：在 {args.data_dir} 中没有找到 Sentinel-2 产品目录。")
        print("请按 README.md 下载 L2A 影像并解压到该目录，或先运行 python week1_local.py --demo")
        return 1

    print(f"\n找到 {len(products)} 景影像，开始按云量 < {args.max_cloud}% 筛选：")
    stacks: list[dict] = []
    ref: dict | None = None
    for prod in products:
        cloud = read_cloud_coverage(prod)
        if cloud is None:
            print(f"  {prod.name}: 云量未知，保留（如需严格筛选请检查 MTD_MSIL2A.xml）")
        elif cloud > args.max_cloud:
            print(f"  {prod.name}: 云量 {cloud:.1f}% → 跳过")
            continue
        else:
            print(f"  {prod.name}: 云量 {cloud:.1f}% → 使用")
        try:
            bands, ref = process_product(prod, ref, args.scale, args.offset)
            stacks.append(bands)
        except (FileNotFoundError, rasterio.errors.RasterioIOError) as exc:
            print(f"  警告：{prod.name} 读取失败（{exc}），已跳过")

    if not stacks:
        print("错误：没有可用影像。请降低 --max-cloud 或检查数据目录结构。")
        return 1

    print(f"\n参与合成：{len(stacks)} 景；像元尺寸：{ref['shape'][1]} × {ref['shape'][0]}")
    composite = median_composite(stacks)
    bsi = calc_bsi(composite)

    print("\n正在出图：")
    save_rgb(rgb_image(composite, ("B04", "B03", "B02")),
             "True color (B4 B3 B2)", out_dir / "true_color.png")
    save_rgb(rgb_image(composite, ("B08", "B04", "B03")),
             "False color (B8 B4 B3, vegetation = red)", out_dir / "false_color.png")
    save_bsi(bsi, out_dir / "bsi.png")

    if args.save_tiff:
        save_geotiff(composite, bsi, ref, out_dir)

    valid = np.isfinite(bsi)
    print(f"\n完成。BSI 有效像元占比: {valid.mean() * 100:.1f}%")
    print("接下来回答 README.md 最后的三个观察问题，然后进入第 2 周。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
