import numpy as np
from matplotlib.path import Path


def points(x):
    a = np.asarray(x, dtype=float).reshape(-1, 2)
    return a[:, 0] + 1j*a[:, 1]


class Animal:
    def __init__(self, x):
        self.outline = x["X"] + 1j*x["Y"]
        self.cues = points(x["cues"])
        self.rf = points(x["RFs"])
        self.radius = x["mean_size"]


def layout_key(coords):
    return tuple(np.round(np.asarray(coords).view(float), 6))


def transform(source, s, end, reflect=False):
    origin, outer = source
    a = (end - s) / ((outer-origin).conjugate() if reflect else outer-origin)
    return a, s, origin, reflect


def project(x, tr):
    a, s, origin, ref = tr
    return s + a*((x-origin).conjugate() if ref else x-origin)


def inverse(x, tr):
    a, s, origin, ref = tr
    z = (x-s)/a
    return origin + (z.conjugate() if ref else z)


def polygon_inside(outline, z):
    p = Path(np.column_stack([outline.real, outline.imag]))
    return p.contains_points(np.column_stack([z.real, z.imag]), radius=1e-8)


def poses(meta, animals):
    _, gc, primary, cue, (s,end,other) = meta
    p, q = animals[primary], animals[1-primary]
    pt=transform(p.cues[[cue,1-cue]],s,end)
    candidates=[transform(q.cues,s,other,ref) for ref in (False,True)]
    rf_center=project(p.rf[gc//2-1 if cue==0 else 3-gc//2],pt)
    rf_radius=p.radius*abs(pt[0])
    rf_disc=rf_center+rf_radius*np.exp(1j*np.linspace(0,2*np.pi,361))
    overlap=[polygon_inside(project(q.outline,t),rf_disc).sum() for t in candidates]
    outside=[]
    for t in candidates:
        z=project(q.outline,t)
        outside.append(np.count_nonzero((abs(z.real)>512.01)|(abs(z.imag)>384.01)))
    return pt,candidates,overlap,outside
