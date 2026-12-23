"""Render the 2-degree Supp Fig 3c analysis as an editable-text SVG."""

import argparse
import csv
from pathlib import Path
from xml.sax.saxutils import escape


AREAS = ("V1", "V4", "IT")
COLORS = {
    "V1": ("#08aadf", "#007aa7", "#777777"),
    "V4": ("#fc8508", "#b85c10", "#777777"),
    "IT": ("#f7222b", "#b72732", "#777777"),
}
LEFTS = (100, 420, 740)
PANEL_WIDTH = 240
TOP_BOUNDS = (48, 230)
BOTTOM_BOUNDS = (290, 390)
TOP_LIMITS = (-0.12, 1.22)
BOTTOM_LIMITS = (-0.06, 0.22)


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("data_dir", type=Path)
    args = parser.parse_args()
    data_dir = args.data_dir
    top_rows = read_rows(data_dir / "panel_c_top_curves.csv")
    lower_rows = read_rows(data_dir / "panel_c_background_curves.csv")
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1100" '
        'height="455" viewBox="0 0 1100 455">',
        '<style>text{font-family:Calibri,Arial,sans-serif;fill:#222}'
        '.axis{stroke:#444;stroke-width:0.8;fill:none}'
        '.reference{stroke:#c9c9c9;stroke-width:0.6;fill:none}'
        '.onset{stroke:#b6b6b6;stroke-width:0.7;'
        'stroke-dasharray:1.5 3;fill:none}</style>',
        '<rect width="1100" height="455" fill="white"/>',
    ]

    def sx(left, time_ms):
        return left + (float(time_ms) + 200) * PANEL_WIDTH / 700

    def sy(value, limits, bounds):
        low, high = limits
        top, bottom = bounds
        return bottom - (float(value) - low) * (bottom - top) / (high - low)

    def line(x1, y1, x2, y2, style):
        parts.append(
            f'<path class="{style}" d="M{x1:.2f},{y1:.2f} '
            f'L{x2:.2f},{y2:.2f}"/>'
        )

    def label(x, y, value, size=9, anchor="start", transform=""):
        extra = f' transform="{transform}"' if transform else ""
        parts.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" '
            f'text-anchor="{anchor}"{extra}>{escape(value)}</text>'
        )

    def path(points):
        return " ".join(
            ("M" if i == 0 else "L") + f"{x:.2f},{y:.2f}"
            for i, (x, y) in enumerate(points)
        )

    def curve(points, color, dashed=False, width=1.4):
        dash = ' stroke-dasharray="5 3"' if dashed else ""
        parts.append(
            f'<path d="{path(points)}" fill="none" stroke="{color}" '
            f'stroke-width="{width}"{dash}/>'
        )

    for area_index, area in enumerate(AREAS):
        left = LEFTS[area_index]
        right = left + PANEL_WIDTH
        colors = COLORS[area]
        top_area = [row for row in top_rows if row["Area"] == area]
        lower_area = [row for row in lower_rows if row["Area"] == area]
        assert len(top_area) == 3 * 68 and len(lower_area) == 68
        n_sites = int(top_area[0]["NSites"])
        assert all(int(row["NSites"]) == n_sites for row in lower_area)
        p_value = float(lower_area[0]["PValue"])

        label(left + PANEL_WIDTH / 2, 28, area, 11, "middle")
        for bounds, limits in ((TOP_BOUNDS, TOP_LIMITS),
                               (BOTTOM_BOUNDS, BOTTOM_LIMITS)):
            line(left, bounds[1], right, bounds[1], "axis")
            line(left, bounds[0], left, bounds[1], "axis")
            line(sx(left, 0), bounds[0], sx(left, 0), bounds[1], "onset")
            line(left, sy(0, limits, bounds), right,
                 sy(0, limits, bounds), "reference")
        for value in (0, 0.6, 1.2):
            y = sy(value, TOP_LIMITS, TOP_BOUNDS)
            line(left - 3, y, left, y, "axis")
            label(left - 7, y + 3, f"{value:g}", 8, "end")
        for value in (0, 0.1, 0.2):
            y = sy(value, BOTTOM_LIMITS, BOTTOM_BOUNDS)
            line(left - 3, y, left, y, "axis")
            label(left - 7, y + 3, f"{value:g}", 8, "end")
        for tick in (-200, 0, 200, 400):
            x = sx(left, tick)
            line(x, BOTTOM_BOUNDS[1], x, BOTTOM_BOUNDS[1] + 3, "axis")
            label(x, BOTTOM_BOUNDS[1] + 15, str(tick), 8, "middle")
        label(left + PANEL_WIDTH / 2, 422,
              "Time from stimulus onset (ms)", 8, "middle")
        label(right, TOP_BOUNDS[0] + 12, f"N={n_sites}", 8, "end")
        label(right, BOTTOM_BOUNDS[0] + 12, f"p = {p_value:.2g}", 8, "end")

        for stratum in (1, 2, 3):
            rows = [row for row in top_area
                    if int(row["RFStratum"]) == stratum]
            assert len(rows) == 68
            for column, dashed in (("PreferredAttended", False),
                                   ("OtherAttended", True)):
                points = [(sx(left, row["TimeMs"]),
                           sy(row[column], TOP_LIMITS, TOP_BOUNDS))
                          for row in rows]
                curve(points, colors[stratum - 1], dashed,
                      1.5 if not dashed else 1.1)

        lower = [(sx(left, row["TimeMs"]),
                  sy(float(row["Mean"]) - float(row["SEM"]),
                     BOTTOM_LIMITS, BOTTOM_BOUNDS)) for row in lower_area]
        upper = [(sx(left, row["TimeMs"]),
                  sy(float(row["Mean"]) + float(row["SEM"]),
                     BOTTOM_LIMITS, BOTTOM_BOUNDS)) for row in lower_area]
        parts.append(
            f'<path d="{path(lower + upper[::-1])} Z" '
            'fill="#d1d1d1" stroke="none"/>'
        )
        curve([(sx(left, row["TimeMs"]),
                sy(row["Mean"], BOTTOM_LIMITS, BOTTOM_BOUNDS))
               for row in lower_area], "#383838")

    label(35, 150, "Response (norm. MUA)", 9, "middle",
          "rotate(-90 35 150)")
    label(35, 341, "Preferred - other (norm. MUA)", 9, "middle",
          "rotate(-90 35 341)")
    label(100, 250,
          "RF on preferred color (light)  |  RF on other color (dark)"
          "  |  RF background (gray)", 8)
    label(100, 265, "Solid: preferred attended     Dashed: other attended", 8)
    label(100, 448,
          "RF center >=2 deg from overlap; background RF >=1 deg from capsules",
          8)
    parts.append("</svg>")
    output = data_dir / "Supp_Fig_3c_overlap_min2.svg"
    output.write_text("\n".join(parts) + "\n", encoding="utf-8")
    print(output)


if __name__ == "__main__":
    main()
