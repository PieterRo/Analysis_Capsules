"""Reproduce Fig. 2a geometry and colors for held-out Comp_back100 accuracies."""
import argparse
import csv
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from fit_animal_orientation import save_csv


COLORS = {"V1":"#7fcff1","V4":"#f9c87f","IT":"#eb515a","All":"#b2b2b2"}
INK = "#1a1f24"
SVG = "http://www.w3.org/2000/svg"
SIZE = (310,117)
SCALE = 5


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def stats(pred, label_key, positive, score_key, *, weight_key=None):
    y = np.array([int(r[label_key]==positive) for r in pred])
    right = (np.array([float(r[score_key]) for r in pred])>0)==y
    _,q = np.unique([int(r["layout"]) for r in pred],return_inverse=True)
    n = q.max()+1
    weights = (np.array([float(r[weight_key]) for r in pred]) if weight_key else
               np.ones(len(pred)))
    base = np.zeros((n,2))
    hit = np.zeros_like(base)
    np.add.at(base,(q,y),weights)
    np.add.at(hit,(q,y),weights*right)
    draw = np.random.default_rng(1284).integers(n,size=(5000,n))
    boot = (hit[draw].sum(axis=1)/base[draw].sum(axis=1)).mean(axis=1)
    lo,hi = np.quantile(boot,[.025,.975])
    return dict(BalancedAccuracyPct=100*(hit.sum(axis=0)/base.sum(axis=0)).mean(),
                QuartetBootstrapSEMPP=100*boot.std(ddof=1),
                CI95LowPct=100*lo,CI95HighPct=100*hi,Trials=int(np.count_nonzero(weights)),
                Quartets=int(n))


def collect(root,folder):
    result = []
    for animal in "NF":
        saved = root/"v1_v4_city_forest_background"
        pooled = root/"all_areas_city_forest_background"
        attention = root/"pooled_hybrid_attention_repeat"
        key = lambda pred,fields: [tuple(r[k] for k in fields) for r in pred]
        bg = {area:read(base/f"{animal}_{file_area}_early_predictions.csv")
              for area,file_area,base in (("V1","V1",saved),("V4","V4",saved),
                                         ("IT","IT",folder),("All","all",pooled))}
        fields = ("trial","layout","fold","background","target_code","weight")
        for area,pred in bg.items():
            assert key(pred,fields)==key(bg["All"],fields)
            row = stats(pred,"background","2","early_logit",weight_key="weight")
            result.append(dict(Decoder="Background",Area=area,Monkey=animal,
                               WindowMs="40-240",**row))
        p_all = read(attention/f"{animal}_pooled_hybrid_attention_scores.csv")
        p_area = read(folder/f"{animal}_area_attention_scores.csv")
        fields = ("trial","stimulus","layout","block","fold","target")
        assert key(p_area,fields)==key(p_all,fields)
        for area in COLORS:
            p = p_all if area=="All" else p_area
            row = stats(p,"target","monkey_image","late" if area=="All" else area)
            result.append(dict(Decoder="Attention",Area=area,Monkey=animal,
                               WindowMs="300-500",**row))
    return result


class Canvas:
    def __init__(self,font,size=SIZE):
        ET.register_namespace("",SVG)
        w,h = size
        self.svg = ET.Element(f"{{{SVG}}}svg",viewBox=f"0 0 {w} {h}",
                              width=f"{w}pt",height=f"{h}pt")
        self.group = self.element("g",{"font-family":"Calibri","fill":INK},parent=self.svg)
        self.image = Image.new("RGB",tuple(n*SCALE for n in size),"white")
        self.draw = ImageDraw.Draw(self.image)
        self.font = font

    def element(self,tag,attributes,parent=None):
        return ET.SubElement(self.group if parent is None else parent,f"{{{SVG}}}{tag}",attributes)

    def path(self,segments,width=.65,stroke=INK):
        fmt = lambda pt: " ".join(f"{z:.3f}" for z in pt)
        d = " ".join(f"M{fmt(s[0])} "+" ".join(f"L{fmt(p)}" for p in s[1:]) for s in segments)
        self.element("path",{"d":d,"fill":"none","stroke":stroke,"stroke-width":f"{width:g}"})
        for s in segments:
            self.draw.line([(x*SCALE,y*SCALE) for x,y in s],fill=stroke,width=round(width*SCALE))

    def rect(self,x,y,w,h,fill,gid):
        assert h>=0
        self.element("rect",dict(x=f"{x:.3f}",y=f"{y:.3f}",width=f"{w:g}",
                                 height=f"{h:.3f}",fill=fill,id=gid))
        self.draw.rectangle((x*SCALE,y*SCALE,(x+w)*SCALE,(y+h)*SCALE),fill=fill)

    def text(self,x,y,value,size=7,anchor="middle",rotate=False):
        attrib = {"x":f"{x:.3f}","y":f"{y:.3f}","font-size":str(size),"text-anchor":anchor}
        if rotate:
            attrib["transform"] = f"rotate(-90 {x:g} {y:g})"
        self.element("text",attrib).text = value
        f = ImageFont.truetype(str(self.font),round(size*SCALE))
        al = {"middle":"ms","end":"rs"}[anchor]
        if not rotate:
            self.draw.text((x*SCALE,y*SCALE),value,font=f,fill=INK,anchor=al)
            return
        w,h = self.image.size
        box = Image.new("RGBA",(w,w))
        ImageDraw.Draw(box).text((w/2,w/2),value,font=f,fill=INK,anchor=al)
        box = box.rotate(90)
        self.image.paste(box,(round(x*SCALE-w/2),round(y*SCALE-w/2)),box)

    def export(self,stem):
        ET.ElementTree(self.svg).write(stem.with_suffix(".svg"),encoding="utf-8")
        self.image.save(stem.with_suffix(".png"))


def render(rows,folder,font_file):
    index = {(r["Decoder"],r["Area"],r["Monkey"]):r for r in rows}
    assert len(index)==len(rows)==16
    panel = Canvas(font_file)
    y = lambda p: 103-1.6*(p-50)
    for j,task in enumerate(("Background","Attention")):
        left = 26+137*j
        panel.path([[(left,9),(left,103),(left+123,103)]])
        panel.text(left+61.5,7,task,9)
        for tick in (50,75,100):
            panel.path([[(left-2.6,y(tick)),(left,y(tick))]])
            if j==0:
                panel.text(left-5,y(tick)+2.4,str(tick),anchor="end")
        for i,(area,fill) in enumerate(COLORS.items()):
            center = left+14.2+30.4*i
            panel.text(center,114,area if area!="All" else "All areas")
            for m,animal in enumerate("NF"):
                r = index[task,area,animal]
                p,s = r["BalancedAccuracyPct"],r["QuartetBootstrapSEMPP"]
                x = center+(m-.5)*10.4
                panel.rect(x-4.25,y(p),8.5,103-y(p),fill,f"{task}-{area}-{animal}")
                hi,lo = y(p+s),y(p-s)
                panel.path([[(x,hi),(x,lo)],[(x-2,hi),(x+2,hi)],[(x-2,lo),(x+2,lo)]])
                panel.text(x,hi-2.6,animal,6.6)
    panel.text(8,56,"Decoding accuracy (%)",8,rotate=True)
    stem = folder/"CompBack100_Fig2a_style_decoder_accuracy"
    panel.export(stem)
    save_csv(stem.with_suffix(".csv"),rows)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args = p.parse_args()
    render(collect(args.cache_root,args.folder),args.folder,args.font_file)
