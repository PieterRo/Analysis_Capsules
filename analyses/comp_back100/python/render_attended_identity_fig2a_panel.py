"""Replot verified Comp_back100 attended-animal accuracies; do not refit."""
import argparse
from pathlib import Path

import numpy as np

from fit_animal_orientation import save_csv
from render_compback100_fig2a import Canvas, COLORS, read

STEM = "CompBack100_attended_animal_accuracy_Fig2a_V1_V4_IT"


def collect(balanced,original):
    pre = "CompBack100_RF_role_balanced_attended_identity"
    layouts = read(balanced/f"{pre}_layout_metrics.csv")
    summary = read(balanced/f"{pre}_summary.csv")
    old = read(original/"CompBack100_Fig2a_style_decoder_accuracy.csv")
    rows = []
    for area in ("V1","V4","IT"):
        for animal,trials in (("N",1920),("F",2880)):
            if area=="IT":
                src = next(r for r in old if (r["Decoder"],r["Area"],r["Monkey"])==
                           ("Attention",area,animal))
                stats = {k:float(src[k]) for k in ("BalancedAccuracyPct","QuartetBootstrapSEMPP",
                                                   "CI95LowPct","CI95HighPct")}
                n = int(src["Quartets"])
                assert trials==int(src["Trials"])
                model = "IT only, unmasked"
            else:
                src = next(r for r in summary if (r["area"],r["animal"],r["metric"])==
                           (area,animal,"Balanced accuracy"))
                local = [r for r in layouts if (r["area"],r["animal"])==(area,animal)]
                v = np.array([float(r["Balanced accuracy"]) for r in local])
                n = len(v)
                assert n==int(src["n_layouts"])==len({r["layout"] for r in local})
                p = v.mean()
                np.testing.assert_allclose(p,float(src["estimate"]),atol=1e-12,rtol=0)
                # The balanced design gives each quartet equal weight.
                draw = np.random.default_rng(1284).integers(n,size=(5000,n))
                boot = v[draw].mean(axis=1)
                lo,hi = np.quantile(boot,[.025,.975])
                stats = dict(BalancedAccuracyPct=100*p,QuartetBootstrapSEMPP=100*boot.std(ddof=1),
                             CI95LowPct=100*lo,CI95HighPct=100*hi)
                model = "Per-site RF-role balanced"
            rows.append(dict(Decoder="Attended animal",Area=area,Monkey=animal,Model=model,
                             WindowMs="300-500",**stats,Trials=trials,Quartets=n))
    return rows


def render(rows,folder,font_file):
    index = {(r["Area"],r["Monkey"]):r for r in rows}
    assert len(index)==len(rows)==6
    panel = Canvas(font_file,size=(126,117))
    left = 26
    width = 92.6
    y = lambda p: 103-1.6*(p-50)
    panel.path([[(left,9),(left,103),(left+width,103)]])
    panel.text(left+width/2,7,"Attended animal",9)
    for tick in (50,75,100):
        panel.path([[(left-2.6,y(tick)),(left,y(tick))]])
        panel.text(left-5,y(tick)+2.4,str(tick),anchor="end")
    for i,area in enumerate(("V1","V4","IT")):
        center = left+14.2+30.4*i
        panel.text(center,114,area)
        for m,animal in enumerate("NF"):
            r = index[area,animal]
            p,s = r["BalancedAccuracyPct"],r["QuartetBootstrapSEMPP"]
            x = center+(m-.5)*10.4
            panel.rect(x-4.25,y(p),8.5,103-y(p),COLORS[area],f"attended-animal-{area}-{animal}")
            hi,lo = y(p+s),y(p-s)
            panel.path([[(x,hi),(x,lo)],[(x-2,hi),(x+2,hi)],[(x-2,lo),(x+2,lo)]])
            panel.text(x,hi-2.6,animal,6.6)
    panel.text(8,56,"Decoding accuracy (%)",8,rotate=True)
    stem = folder/STEM
    panel.export(stem)
    save_csv(stem.with_suffix(".csv"),rows)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("rf_balanced_folder",type=Path)
    p.add_argument("original_fig2a_folder",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    a = p.parse_args()
    render(collect(a.rf_balanced_folder,a.original_fig2a_folder),a.output,a.font_file)
