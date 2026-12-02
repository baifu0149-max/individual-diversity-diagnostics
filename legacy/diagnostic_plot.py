"""从结果表绘制中文诊断图。"""
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import numpy as np

from quickqc import PANELS, rows


PANEL_NAMES = ("常规", "固定位点·常规分型", "严格")
COLORS = ("#176A76", "#6B6A99", "#BA5C34")


def configure_font():
    choices = ["Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC", "SimHei", "PingFang SC", "WenQuanYi Zen Hei"]
    installed = {entry.name for entry in font_manager.fontManager.ttflist}
    name = next((name for name in choices if name in installed), None)
    if name is None:
        raise ValueError("绘制中文诊断图需要中文字体，如 Noto Sans CJK SC 或微软雅黑")
    plt.rcParams.update({"font.family": name, "axes.unicode_minus": False, "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False})


def draw(directory: Path):
    configure_font()
    data = list(rows(directory / "per_herd.tsv"))
    groups = list(dict.fromkeys(r["herd"] for r in data))
    sites = {(r["herd"], r["panel"]): r for r in data}
    overlaps = defaultdict(list)
    for row in rows(directory / "split_top20.tsv"):
        if row["status"] == "可估":
            overlaps[row["herd"], row["panel"]].append(float(row["jaccard"]))

    fig, axes = plt.subplots(3, 2, figsize=(max(11.5, 1.18 * len(groups)), 10.2), layout="constrained")
    panels = [("A  群内杂合超额", "观测减期望（百分点）", "excess_pp"),
              ("B  个体深度与杂合度", "Spearman 秩相关", "rho_Ho_depth"),
              ("C  两半染色体的排名", "分半秩相关中位数", "split_median"),
              ("D  两半染色体的前列名单", "交集人数 / 并集人数（中位数）", None)]
    for ax, (title, unit, key) in zip(axes.flat, panels):
        for j, panel in enumerate(PANELS):
            for i, group in enumerate(groups):
                values = overlaps[group, panel]
                if key:
                    text = sites[group, panel][key]
                    value = np.nan if text == "NA" else float(text)
                else:
                    value = np.median(values) if values else np.nan
                x = i + (j - 1) * .24
                if np.isfinite(value):
                    ax.plot(x, value, "o", markersize=8, color=COLORS[j])
                else:
                    ax.annotate("NA", (x, .04), xycoords=("data", "axes fraction"), ha="center",
                                va="bottom", fontsize=7, color=COLORS[j])
        ax.set(xlim=(-.55, len(groups) - .45), xticks=range(len(groups)), ylabel=unit)
        ax.set_xticklabels(groups, rotation=25 if max(map(len, groups)) > 8 or len(groups) > 4 else 0)
        if key in ("rho_Ho_depth", "split_median"):
            ax.set_ylim(-1.09, 1.09)
        if key is None:
            ax.set_ylim(-.06, 1.08)
        ax.axhline(0, lw=.7, color="#A6B3B0", zorder=0)
        ax.set_title(title, loc="left", fontweight="bold")
        ax.grid(axis="y", alpha=.18)

    pooled = defaultdict(lambda: [0, 0, 0])
    for row in rows(directory / "gq_by_dp_gt.tsv"):
        cell = pooled[int(row["DP"]), row["GT"]]
        for j, key in enumerate(("n_valid", "n_gq20", "n_gq30")):
            cell[j] += int(row[key])
    depths = sorted({d for d, _ in pooled})
    shown = [d for d in depths if d <= 20] or depths
    for gate, ax in enumerate(axes[2], 1):
        for gt, label, color, marker in zip(("0/0", "0/1", "1/1"),
                                            ("参考纯合 0/0", "杂合 0/1", "替代纯合 1/1"),
                                            COLORS, ("o", "s", "^")):
            rates = [100 * pooled[d, gt][gate] / pooled[d, gt][0] if pooled[d, gt][0] else np.nan for d in shown]
            # Marker edges retain overplotted genotype series at 0% and 100%.
            ax.plot(shown, rates, color=color, marker=marker, markersize=6, alpha=.85,
                    lw=1, markerfacecolor="none", label=label)
        if not depths:
            ax.text(.5, .5, "无完整的 GT、DP、GQ", transform=ax.transAxes, ha="center")
        ax.set(ylim=(-6, 106), ylabel="通过率（%）", xlabel="精确分型深度 DP")
        ax.set_title(("E  质量门槛 GQ ≥ 20", "F  质量门槛 GQ ≥ 30")[gate-1], loc="left", fontweight="bold")
        ax.grid(axis="y", alpha=.18)
        if 0 < len(shown) <= 12:
            ax.set_xticks(shown)
    axes[2, 0].legend(fontsize=8, loc="center left")
    handles = [Line2D([], [], marker="o", linestyle="", color=c, label=p) for c, p in zip(COLORS, PANEL_NAMES)]
    fig.legend(handles=handles, loc="outside upper right", ncols=3, frameon=False)
    fig.suptitle("个体杂合度排名诊断", x=.01, ha="left", fontsize=19, fontweight="bold")
    note = "C、D 仅汇总两半均有名次差异的划分。NA 表示无法估计。E、F 汇总各群计数"
    note += "，图示深度 ≤ 20，完整深度见表。" if len(shown) < len(depths) else "。"
    fig.supxlabel(note, fontsize=9, color="#414B48")
    fig.savefig(directory / "诊断图.png", dpi=160, facecolor="white")
    plt.close(fig)
