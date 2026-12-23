"""Plot CompBack100 IT position prediction on held-out stimulus repeats."""
import argparse
import csv
from pathlib import Path

from render_compback100_prf_target_distractor import (
    BLUE, GRAY, RED, SUBJECTS, PercentFormatter, MultipleLocator,
    export, font_manager, np, plt,
)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--font-file", type=Path, required=True)
    p.add_argument("--add-sigmoid", action="store_true")
    args = p.parse_args()
    font_manager.fontManager.addfont(args.font_file)
    font = font_manager.FontProperties(fname=args.font_file).get_name()
    plt.rcParams.update({"font.family": font, "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False})
    stem = args.folder / "CompBack100_IT_pRF_repeat_CV"
    with stem.with_suffix(".csv").open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream)
                if r["scoring"] == "repeat_means" and r["time_ms"]]
    if args.add_sigmoid:
        from fit_orientation_difference_sigmoid import fit
        from scipy.special import expit

    fit_rows = []
    fit_color = "#9A6118"
    fig, axes = plt.subplots(2, 2, sharex=True, sharey=True, figsize=(7.85, 5.45))
    for j, (animal, name) in enumerate(SUBJECTS):
        data = [r for r in rows if r["animal"] == animal]
        for i, series in enumerate([
                [("target", RED, "Target / foreground"), ("distractor", BLUE, "Distractor / rear")],
                [("target-minus-distractor", GRAY, None)]]):
            ax = axes[i, j]
            ax.axvspan(300, 500, color="#F0F0F0", zorder=0)
            ax.axhline(0, color="#858585", lw=.65, zorder=1)
            ax.axvline(0, color="#858585", lw=.65, zorder=1)
            for role, color, label in series:
                use = [r for r in data if r["metric"] == role]
                t, y, sd = np.array([[float(r[k]) for k in ("time_ms", "value", "bootstrap_sd")]
                                     for r in use]).T
                assert len(t) == 35 and np.all(np.diff(t) == 20)
                assert min(y - sd) >= -.015 and max(y + sd) <= .12
                ax.fill_between(t, y-sd, y+sd, color=color, alpha=.14, lw=0)
                ax.plot(t, y, color=color, lw=1.5, label=label)
                if args.add_sigmoid and role == "target-minus-distractor":
                    fitted = fit(t, y)
                    fit_rows.append(dict(animal=animal, **fitted))
                    t50, tau, amp = (fitted[k] for k in ("t50_ms", "tau_ms", "amplitude"))
                    tf = np.linspace(fitted["first_fit_bin_ms"], fitted["last_fit_bin_ms"], 200)
                    ax.plot(tf, amp*expit((tf-t50)/tau), color=fit_color, lw=1.3,
                            linestyle="--", label="Sigmoid fit")
                    ax.vlines(t50, 0, amp/2, colors=fit_color, lw=.8, linestyles=":")
                    ax.scatter([t50], [amp/2], s=18, edgecolors=fit_color,
                               facecolors="white", linewidths=1, zorder=5)
                    ax.text(.34, .89, f"t₅₀ = {t50:.0f} ms", color=fit_color, fontsize=11,
                            transform=ax.transAxes, ha="left", va="top")
            ax.set(xlim=(-200, 500), ylim=(-.015, .12), xticks=[-200, 0, 200, 400, 500])
            ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.yaxis.set_major_locator(MultipleLocator(.03))
            if j == 0:
                ax.set_ylabel("Unique position ΔR²" if i == 0 else "Target − distractor\nΔR²",
                              fontsize=10)
            if i == 1:
                ax.set_xlabel("Time from stimulus onset (ms)", fontsize=10)
            ax.tick_params(labelsize=9, labelleft=True)
        axes[0, j].set_title(f"{name}\n{data[0]['n_layouts']} layouts, {data[0]['n_sites']} IT sites",
                             fontsize=11, pad=7)
    fig.suptitle("Comp_back100 | IT prediction from object position", fontsize=13, y=.98)
    fig.text(.5, .925, "Five-fold trial-repeat CV  |  Shading: ±1 bootstrap SD",
             ha="center", fontsize=9)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    suffix = "_timecourses"
    if args.add_sigmoid:
        h, l = axes[1, 0].get_legend_handles_labels()
        handles += h
        labels += l
        suffix += "_sigmoid"
        with (args.folder / (stem.name + suffix + ".csv")).open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fit_rows[0].keys())
            writer.writeheader()
            writer.writerows(fit_rows)
    fig.legend(handles, labels, ncol=len(labels), loc="lower center", frameon=False, fontsize=9)
    fig.subplots_adjust(left=.113, right=.977, top=.825, bottom=.18, hspace=.22, wspace=.23)
    export(fig, args.folder / (stem.name + suffix))


if __name__ == "__main__":
    main()
