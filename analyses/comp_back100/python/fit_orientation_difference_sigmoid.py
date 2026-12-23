"""Fit the capped zero-baseline half-rise sigmoid to the paired difference."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit


def fit(t, y):
    keep = (80 <= t) & (t <= 450)
    tx, obs = t[keep], y[keep]
    assert np.all(np.diff(t)==20)
    cap = np.max(np.convolve(y,np.ones(5)/5,mode="same")[keep])
    assert cap>0 and len(tx)>6
    lo = [0,(tx.min()-100)/100,.05]
    hi = [1,(tx.max()+100)/100,.8]
    x=tx/100

    def err(p):
        a,mid,tau=p
        return a*cap*expit((x-mid)/tau)-obs

    def derivative(p):
        a,mid,tau=p
        z=(x-mid)/tau
        s=expit(z)
        q=-a*cap*s*(1-s)/tau
        return np.c_[cap*s,q,q*z]

    fits = [least_squares(err,[.85,m/100,s/100],jac=derivative,bounds=(lo,hi),
                          ftol=1e-10,xtol=1e-10,gtol=1e-10)
            for m in (85,150,220,320,445) for s in (10,40,65)]
    best=min((f for f in fits if f.success),key=lambda f:f.cost)
    amplitude,t50,tau = best.x*[cap,100,100]
    assert np.isclose(amplitude*expit((t50-t50)/tau),amplitude/2)
    return dict(t50_ms=t50,tau_ms=tau,amplitude=amplitude,amplitude_cap=cap,
                at_tau_upper_bound=int(np.isclose(tau,80,atol=1e-5,rtol=0)),
                at_amplitude_cap=int(np.isclose(amplitude,cap,atol=1e-8,rtol=0)),
                first_fit_bin_ms=tx.min(),last_fit_bin_ms=tx.max(),sse=2*best.cost)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("timecourses",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    with args.timecourses.open(newline="") as stream:
        rows=list(csv.DictReader(stream))
    result=[]
    for animal in "NF":
        t,y=np.array([[float(r[k]) for k in ("time_ms","value")] for r in rows
                      if r["animal"]==animal and r["role"]=="attended-minus-unattended"
                      and r["time_ms"]]).T
        result.append(dict(animal=animal,**fit(t,y)))
    with args.output.open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=result[0].keys())
        writer.writeheader()
        writer.writerows(result)
    for r in result:
        print(r)


if __name__=="__main__":
    main()
