"""Use the published Fig. 2d palette and grouped layout for Comp_back100."""
import argparse
import csv
from pathlib import Path

from render_compback100_fig2a import Canvas


PAIR = ("V1-V4","V1-IT","V4-IT")
TASK = (("background","#a97720","Bg."),("attention","#3279a1","Att."))


def main(folder,font):
    stem = folder/"CompBack100_Fig2d_style_decoder_noise"
    with stem.with_suffix(".csv").open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["window"]=="Late"]
    assert len(rows)==6
    panel = Canvas(font,size=(372,318))
    panel.element("title",{}).text = "Comp_back100 decoder residual correlations, 300–500 ms"
    at = lambda p:239-320*p
    panel.path([[(70,40),(70,272),(353,272)]],width=.95)
    panel.path([[(70,at(0)),(353,at(0))]],width=.75,stroke="#777d82")
    for r in (-.1,0,.1,.2,.3,.4,.5,.6):
        y = at(r)
        panel.path([[(65,y),(70,y)]],width=.85)
        panel.text(61,y+4,f"{r:g}",size=12,anchor="end")
    for i,pair in enumerate(PAIR):
        cx = 117+94.5*i
        panel.text(cx,29,pair.replace("-","–"),size=16)
        for j,(task,fill,label) in enumerate(TASK):
            xc = cx+(j-.5)*39
            panel.path([[(xc,272),(xc,277)]],width=.85)
            panel.text(xc,294,label,size=13)
            for m,monkey in enumerate("NF"):
                r = next(r for r in rows if (r["animal"],r["area_pair"])==(monkey,pair))
                v,s = float(r[f"{task}_r"]),float(r[f"{task}_sem"])
                x = xc+(m-.5)*16
                y,top = at(v),at(v+s)
                assert 40<top<272 and 40<y<272
                panel.rect(x-6.75,min(y,at(0)),13.50,abs(y-at(0)),fill,
                           f"{pair}-{task}-{monkey}")
                panel.path([[(x,y),(x,top)],[(x-5,top),(x+5,top)]],width=.95)
                panel.text(x,top-6,monkey,size=11)
    panel.text(31,157,"Decoder residual correlation (Pearson r)",size=13,rotate=True)
    panel.text(211.5,313,"300–500 ms  |  matched trials  |  layout-bootstrap SEM",size=9)
    panel.export(stem)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args = p.parse_args()
    main(args.folder,args.font_file)
