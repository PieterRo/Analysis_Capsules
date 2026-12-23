"""Editable Fig. 2a-style plot of attended-animal decoding on distant background."""
import argparse
from pathlib import Path

import numpy as np

from render_compback100_fig2a import Canvas,COLORS,read

STEM = "CompBack100_distant_background_attended_identity_2deg"


def main(folder,font):
    rows = read(folder/f"{STEM}_summary.csv")
    data = {(r["area"],r["animal"]):r for r in rows}
    assert len(data)==4
    lower = [float(r["balanced_accuracy"])-float(r["sem"]) for r in rows]
    ymin = min(50,10*np.floor((100*min(lower)-1)/10))
    y = lambda p: 103-80*(p-ymin)/(100-ymin)
    left,width = 26,62.2
    canvas = Canvas(font,size=(101,117))
    canvas.path([[(left,9),(left,103),(left+width,103)]])
    if ymin<50:
        canvas.path([[(left,y(50)),(left+width,y(50))]],width=.55,stroke="#8b9094")
    canvas.text(left+width/2,7,"Background RFs",8)
    for tick in sorted(set((ymin,50,75,100))):
        canvas.path([[(left-2.6,y(tick)),(left,y(tick))]])
        canvas.text(left-5,y(tick)+2.4,str(int(tick)),anchor="end")
    for i,area in enumerate(("V1","V4")):
        center = left+16+30.4*i
        canvas.text(center,114,area)
        for m,animal in enumerate("NF"):
            r = data[area,animal]
            p,s = (100*float(r[k]) for k in ("balanced_accuracy","sem"))
            x = center+(m-.5)*10.4
            canvas.rect(x-4.25,min(y(p),y(50)),8.5,abs(y(50)-y(p)),COLORS[area],
                        f"background-{area}-{animal}")
            hi,lo = y(p+s),y(p-s)
            canvas.path([[(x,hi),(x,lo)],[(x-2,hi),(x+2,hi)],[(x-2,lo),(x+2,lo)]])
            canvas.text(x,min(hi,y(50))-2.6,animal,6.6)
    canvas.text(8,56,"Decoding accuracy (%)",8,rotate=True)
    canvas.export(folder/STEM)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    a = p.parse_args()
    main(a.folder,a.font_file)
