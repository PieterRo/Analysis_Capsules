"""Compare saved GridHalf fits with the archived/corrected CompHalf fits."""

import argparse
import csv
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.lines import Line2D


AREAS = ("V1", "V4", "IT")
METHODS = {"elastic_net": "Elastic net", "dprime": "d\N{PRIME} weighting"}
MONKEYS = {"N": "Nilson", "F": "Figaro"}
COLORS = {"Grid": "#126c81", "CompHalf": "#a75224"}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def truth(x):
    return x.lower() in ("1", "true")


def outside(t):
    return not 80 <= t <= 450


def comp_rows(root, monkey):
    if monkey == "N":
        folder = root / "CompHalf grid latency checkpoint"
        slopes = read(folder / "CompHalf_slopes_and_sensitivity.csv")
        bins = read(folder / "CompHalf_t50_six_bins.csv")
        return [r for r in slopes if r["monkey"] == monkey], [
            r for r in bins if r["monkey"] == monkey]
    folder = root / "Figaro CompHalf area correction"
    slopes = read(folder / "Figaro_CompHalf_corrected_slopes.csv")
    bins = read(folder / "Figaro_CompHalf_corrected_six_bins.csv")
    for r in slopes:
        for new, old in zip(
                ("method", "train", "primary_ms_per_growth_cone", "all_six_ms_per_growth_cone",
                 "primary_ci_low", "primary_ci_high", "nRFSites"),
                ("weighting", "training", "selectedSlopeMsPerCone", "allSixSlopeMsPerCone",
                 "slopeCILow", "slopeCIHigh", "n_sites")):
            r[new] = r[old]
    for r in bins:
        for new, old in zip(
                ("method", "train", "bin", "growth_cones_median", "t50_ms",
                 "t50_95CI_low", "t50_95CI_high", "in_primary_slope"),
                ("weighting", "training", "group", "growthMedian", "t50Ms",
                 "t50CILowMs", "t50CIHighMs", "used_in_primary_slope")):
            r[new] = r[old]
    return slopes, bins


def compare(metadata, reference):
    summary, all_bins = [], []
    for monkey in MONKEYS:
        comp_slopes, comp_bins = comp_rows(reference, monkey)
        for mode in ("all", "intact"):
            stem = f"GridHalf_{monkey}_train_{mode}_eval_{mode}"
            grid_bins = read(metadata / f"{stem}_bins.csv")
            for g in read(metadata / f"{stem}_slopes.csv"):
                area, method = g["area"], g["method"]
                def matches(r):
                    return (r["train"], r["evaluation"], r["method"], r["area"]) == (
                        mode, mode, method, area)
                gb = sorted(filter(matches, grid_bins), key=lambda r: int(r["bin"]))
                cb = sorted(filter(matches, comp_bins), key=lambda r: int(r["bin"]))
                cs, = filter(matches, comp_slopes)
                assert len(gb) == len(cb) == 6 and g["status"] == "ok"
                row = dict(monkey=monkey, area=area, method=method, train=mode, evaluation=mode)
                result = row.copy()
                for label, src, bins, fields in [
                        ("grid", g, gb, ("primarySlope", "allSixSlope", "ciLow", "ciHigh",
                                         "growthMedian", "t50", "t50Low", "t50High", "inPrimarySlope")),
                        ("comphalf", cs, cb, (
                            "primary_ms_per_growth_cone", "all_six_ms_per_growth_cone",
                            "primary_ci_low", "primary_ci_high", "growth_cones_median",
                            "t50_ms", "t50_95CI_low", "t50_95CI_high", "in_primary_slope"))]:
                    slope, all_six, low, high, distance, t50, tlow, thigh, primary = fields
                    x = np.array([float(b[distance]) for b in bins])
                    y = np.array([float(b[t50]) for b in bins])
                    keep = np.array([truth(b[primary]) for b in bins])
                    flags = np.array([outside(t) for t in y])
                    assert keep.tolist() == [area != "IT", True, True, True, True, True]
                    np.testing.assert_allclose(np.polyfit(x[keep], y[keep], 1)[0],
                                               float(src[slope]), rtol=1e-8, atol=1e-8)
                    for j, b in enumerate(bins):
                        all_bins.append(dict(row, dataset=label, bin=j+1, in_primary=keep[j],
                                             distance=x[j], t50_ms=y[j], t50_ci_low_ms=b[tlow],
                                             t50_ci_high_ms=b[thigh], t50_outside_80_450=flags[j],
                                             n_layouts=b.get("nPairs", b.get("nQuartets",
                                                         b.get("n_quartets_contributing", ""))),
                                             n_sites=b.get("nSites", ""),
                                             n_site_layouts=b.get("nSitePairs", "")))
                    result.update({label + "_" + key: value for key, value in dict(
                        slope=float(src[slope]), slope_all_six=float(src[all_six]),
                        ci_low=float(src[low]), ci_high=float(src[high]),
                        reported_sites=src["nRFSites"], primary_min_distance=min(x[keep]),
                        primary_max_distance=max(x[keep]), t50_outside_primary=sum(flags & keep),
                        t50_outside_all_six=sum(flags)).items()})
                    if label == "grid":
                        assert sum(flags) == int(src["nExtrapolatedT50"])
                result.update(grid_layouts=g["nScorablePairs"], grid_train_layouts=g["nTrainPairs"],
                              grid_slope_legacy_calibration=float(g["slopeUsingLegacyCalibration"]),
                              grid_valid_bootstraps=g["nValidBootstrap"],
                              grid_insample_accuracy=g["elasticInSampleAccuracy"])
                summary.append(result)
    return summary, all_bins


def plot_slopes(output, summary, mode):
    fig, axes = plt.subplots(2, 2, sharex=True, figsize=(7.8, 4.65))
    for i, (monkey, name) in enumerate(MONKEYS.items()):
        for j, (method, title) in enumerate(METHODS.items()):
            ax = axes[i, j]
            ax.set_title(f"{name} | {title}", loc="left")
            ax.axvline(0, color="#a6adb0", lw=0.8, zorder=0)
            for r in summary:
                if (r["monkey"], r["method"], r["train"]) != (monkey, method, mode):
                    continue
                y = 2 - AREAS.index(r["area"])
                for label, offset in (("Grid", -0.13), ("CompHalf", 0.13)):
                    p = label.lower() + "_"
                    extrap = r[p+"t50_outside_primary"] > 0
                    color = COLORS[label]
                    ax.hlines(y+offset, r[p+"ci_low"], r[p+"ci_high"], color=color,
                              lw=1.2, alpha=0.75, ls=":" if extrap else "-")
                    ax.plot(r[p+"slope"], y+offset, "o", ms=5, mec=color,
                            mfc="white" if extrap else color, zorder=3)
            ax.set_yticks(range(3), AREAS[::-1])
            ax.set_ylim(-0.45, 2.45)
            ax.tick_params(axis="y", length=0)
            ax.spines[["top", "right", "left"]].set_visible(False)
    labels = [Line2D([0], [0], color=c, marker="o", label=n) for n, c in COLORS.items()]
    labels.append(Line2D([0], [0], color="#5e666c", marker="o", markerfacecolor="white",
                         ls=":", label="Primary slope uses t50 outside 80-450 ms"))
    fig.suptitle("Attention latency by growth-cone distance", x=0.08, ha="left", fontsize=15)
    fig.text(0.08, 0.887, "All eligible layouts" if mode == "all" else "Intact layouts only",
             fontsize=10, color="#526067")
    fig.supxlabel("Slope (ms per growth cone); intervals: 95% site bootstrap", y=0.123)
    fig.legend(handles=labels, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 0.015),
               frameon=False, fontsize=9)
    fig.subplots_adjust(left=0.08, bottom=0.22, top=0.8, right=0.97, wspace=0.19, hspace=0.42)
    stem = "Grid_vs_CompHalf_slopes" + ("_intact" if mode == "intact" else "")
    for suffix in ("png", "pdf"):
        fig.savefig(output / f"{stem}.{suffix}", dpi=200)
    plt.close(fig)


def plot_grid_fits(output, metadata):
    palette = ("#2457a5", "#007b9e", "#158055", "#8c8a14", "#ad6219", "#bd2c38")
    for monkey, name in MONKEYS.items():
        fig, axes = plt.subplots(2, 3, sharex=True, figsize=(10, 5))
        with h5py.File(metadata / f"GridHalf_{monkey}_train_all_eval_all.mat") as f:
            t = f["OUT/time"][:, 0]
            panel = f["OUT/results"]
            for j, area in enumerate(AREAS):
                for i, title in enumerate(METHODS.values()):
                    ax = axes[i, j]
                    r = f[panel[i, j]]
                    ax.axhline(0, color="#b5bdc1", lw=0.7)
                    ax.axvspan(80, 450, color="#eef0f1", zorder=-1)
                    for b, color in enumerate(palette):
                        ax.plot(t, r["baselineCorrected"][:, b], color=color, lw=0.95)
                        ax.plot(t, r["fit"][:, b], color=color, ls="--", lw=0.9)
                        v = r["t50"][:].ravel()[b]
                        if not outside(v):
                            ax.axvline(v, color=color, lw=0.8, alpha=0.45)
                    ax.set_title(f"{area} | {title}", loc="left")
                    ax.spines[["top", "right"]].set_visible(False)
        fig.suptitle(f"{name} | Grid attention time courses", x=0.08, ha="left", fontsize=15)
        fig.supxlabel("Time from stimulus onset (ms)", y=0.105)
        fig.supylabel("Baseline-corrected attention score", x=0.012, fontsize=10)
        fig.legend(handles=[Line2D([0], [0], color=c, label=str(k))
                            for k, c in enumerate(palette, 1)],
                   title="Distance group (near to far); data solid, fits dashed", ncol=6,
                   loc="lower center", frameon=False, bbox_to_anchor=(0.52, -0.006))
        fig.subplots_adjust(left=0.085, right=0.98, bottom=0.21, top=0.84, hspace=0.4, wspace=0.35)
        fig.savefig(output / f"GridHalf_{name}_fit_diagnostics.png", dpi=180)
        plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("metadata", type=Path)
    cli.add_argument("reference", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    args.output.mkdir()
    font = Path("/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf")
    if font.is_file():
        font_manager.fontManager.addfont(font)
        plt.rcParams["font.family"] = "Calibri"
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 10})
    slopes, bins = compare(args.metadata, args.reference)
    write(args.output / "Grid_vs_CompHalf_slopes.csv", slopes)
    write(args.output / "Grid_vs_CompHalf_six_bins.csv", bins)
    for condition in ("all", "intact"):
        plot_slopes(args.output, slopes, condition)
    plot_grid_fits(args.output, args.metadata)
