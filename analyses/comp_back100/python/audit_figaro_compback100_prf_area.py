"""Separate pRF selection from denominator changes on identical layout folds."""
import argparse
import csv
from pathlib import Path

import numpy as np

from fit_animal_orientation import design, make_folds, save_csv, site_gate
from fit_compback100_prf import MODELS, fit_error, responses, weights


FIELD_METHODS=("overlap_mass","mask_average")
SCORINGS=("mass","visible_area","species_constant","species_role_constant",
          "unoccluded_area","target_area_only","rear_area_only",
          "mean_role_area_negative_control")
METRICS=("target","distractor","target-minus-distractor","joint")


def divisors(area,train):
    a=area.reshape(-1,2)
    target=np.arange(len(a))%2
    object_ids=np.column_stack((target,1-target))
    one=np.ones_like(a)
    typical=np.empty_like(a)
    by_role=np.empty_like(a)
    for i in range(2):
        pooled=(object_ids==i)&train[:,None]
        typical[object_ids==i]=a[pooled].mean()
        for role in range(2):
            assigned=object_ids[:,role]==i
            by_role[assigned,role]=a[assigned&train,role].mean()
    full=area.copy()
    full[:,:,1]=area[:,::-1,0]
    np.testing.assert_array_less(-1e-8,full.reshape(-1,2)-a)
    return {
        "mass":one,"visible_area":a,
        "species_constant":typical,"species_role_constant":by_role,
        "unoccluded_area":full.reshape(-1,2),
        "target_area_only":np.column_stack((a[:,0],one[:,1])),
        "rear_area_only":np.column_stack((one[:,0],a[:,1])),
        "mean_role_area_negative_control":np.broadcast_to(a[train].mean(axis=0),a.shape),
    }


def fit_crossed(areas,mass,fields,templates,sites,y,var,pair,gate_data,fold):
    foreground=(np.arange(len(y))%2==1)
    z=np.c_[np.ones(len(y)),foreground]
    condition_fold=np.repeat(fold,2)
    angular_cache={tuple(c):i for i,c in enumerate(templates)}
    assert len(angular_cache)==len(templates)
    method_index={}
    for row in fields:
        identity=(row["method"],int(row["fold"])-1,int(row["site"]))
        assert identity not in method_index
        method_index[identity]=angular_cache[tuple(float(row[q]) for q in
                                                   ("x_pixels","y_pixels","sigma_pixels"))]
    matrix=mass.reshape(len(y),2,-1)
    counts=np.zeros(len(sites),dtype=int)
    errors={(g,d):np.zeros((len(sites),4,1)) for g in FIELD_METHODS for d in SCORINGS}
    field_comparison=[]
    for k in range(5):
        gate,_=site_gate(*gate_data,pair[fold!=k],.5)
        used=np.flatnonzero(gate)
        selector_fields={method:np.array([method_index[method,k,sites[i]] for i in used])
                         for method in FIELD_METHODS}
        assert len(used)==sum(row["method"]=="mask_average" and int(row["fold"])==k+1
                             for row in fields)
        counts[used]+=1
        train,test=condition_fold!=k,condition_fold==k
        den=divisors(areas,train)
        w=weights(var,train)
        for entry,(i,site) in enumerate(zip(used,sites[used])):
            a,b=(selector_fields[m][entry] for m in FIELD_METHODS)
            center_delta=templates[b,:2]-templates[a,:2]
            field_comparison.append(dict(site=int(site),fold=k+1,matched=int(a==b),
                                         shift_px=float(np.linalg.norm(center_delta)),
                                         sigma_mass_px=templates[a,2],sigma_average_px=templates[b,2]))
            e0=fit_error(y[:,:,i],w[:,:,i],z,train,test)
            for selection,candidate in ((FIELD_METHODS[0],a),(FIELD_METHODS[1],b)):
                for scoring in SCORINGS:
                    features=matrix[:,:,candidate]/den[scoring]
                    features/=features[train].max(axis=0)
                    x=np.c_[z,features]
                    e=errors[selection,scoring][i]
                    e[0]+=e0
                    for j,cols in enumerate(MODELS[1:],1):
                        e[j]+=fit_error(y[:,:,i],w[:,:,i],x[:,cols],train,test)
        print("Fold",k+1,"crossed",len(used),"matched sites",flush=True)
    matched=counts>0
    assert matched.sum()==207
    result={}
    for key,error in errors.items():
        e=error[matched,:,0]
        t=(e[:,2]-e[:,3])/e[:,0]
        d=(e[:,1]-e[:,3])/e[:,0]
        result[key]=np.c_[t,d,t-d,1-e[:,3]/e[:,0]]
    for g in FIELD_METHODS:
        np.testing.assert_allclose(result[g,"mass"],result[g,"mean_role_area_negative_control"],
                                   atol=1e-9,rtol=0)
    return result,field_comparison


def summarize(scores,reference):
    n=len(scores["overlap_mass","mass"])
    boot=np.random.default_rng(1335).integers(n,size=(5000,n))
    draws={q:np.median(x[boot],axis=1) for q,x in scores.items()}
    estimates={q:np.median(x,axis=0) for q,x in scores.items()}

    def row(selection,divisor,stat,x,b):
        lo,hi=np.quantile(b,[.025,.975])
        return dict(gaussian_selection=selection,divisor=divisor,metric=stat,
                    value=x,ci_low=lo,ci_high=hi,n_sites=n)

    original={"overlap_mass":"mass","mask_average":"visible_area"}
    for g,d in original.items():
        for j,key in enumerate(METRICS):
            np.testing.assert_allclose(estimates[g,d][j],reference[g,key],atol=1e-10,rtol=0)
    rows=[row(g,d,key,estimates[g,d][i],draws[g,d][:,i])
          for g,d in scores for i,key in enumerate(METRICS)]
    simple=[]
    for key in ("target-minus-distractor","joint"):
        i=METRICS.index(key)
        a,b,c,d=(estimates[q][i] for q in
                 [("overlap_mass","mass"),("overlap_mass","visible_area"),
                  ("mask_average","mass"),("mask_average","visible_area")])
        aa,bb,cc,dd=(draws[q][:,i] for q in
                     [("overlap_mass","mass"),("overlap_mass","visible_area"),
                      ("mask_average","mass"),("mask_average","visible_area")])
        for name,value,vals in [
                ("total",d-a,dd-aa),
                ("direct_area_at_mass_field",b-a,bb-aa),
                ("direct_area_at_average_field",d-c,dd-cc),
                ("selection_at_mass_scoring",c-a,cc-aa),
                ("selection_at_average_scoring",d-b,dd-bb),
                ("mean_direct_area",((b-a)+(d-c))/2,((bb-aa)+(dd-cc))/2),
                ("mean_field_selection",((c-a)+(d-b))/2,((cc-aa)+(dd-bb))/2),
                ("interaction",(d-c)-(b-a),(dd-cc)-(bb-aa))]:
            lo,hi=np.quantile(vals,[.025,.975])
            simple.append(dict(metric=key,component=name,value=value,ci_low=lo,ci_high=hi,n_sites=n))
    return rows,simple


def summarize_geometry(area):
    out=[]
    for g,obj in enumerate(("crocodile","monkey_image")):
        for f,role in ((g,"target"),(1-g,"distractor")):
            i=int(role=="distractor")
            x=area[:,f,i]
            out.append(dict(animal_image=obj,role=role,area_mean=float(x.mean()),
                            area_median=float(np.median(x)),area_min=int(x.min()),area_max=int(x.max())))
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry",type=Path)
    p.add_argument("prf_folder",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("time_cache_dir",type=Path)
    p.add_argument("figaro_trial_cache",type=Path)
    args=p.parse_args()
    with args.geometry.open(newline="") as stream:
        g=[row for row in csv.DictReader(stream) if row["monkey"]=="F"]
    _,_,place=design(g)
    fold=make_folds(place,5123)
    _,y,v,sites,pair,gate_data,_=responses("F",args)
    with np.load(args.prf_folder/"F_gaussian_visible_library.npz") as f:
        mass,areas,templates=(f[key] for key in ("mass","areas","templates"))
    with (args.prf_folder/"CompBack100_IT_pRF_selected_fields.csv").open(newline="") as f:
        fields=[r for r in csv.DictReader(f) if r["animal"]=="F"]
    result,field_comparison=fit_crossed(areas,mass,fields,templates,sites,y[:,:1],
                                       v[:,:1],pair,gate_data,fold)
    with (args.prf_folder/"CompBack100_IT_pRF_scores.csv").open(newline="") as f:
        old={(r["method"],r["metric"]):float(r["value"]) for r in csv.DictReader(f)
             if r["animal"]=="F" and r["time_ms"]==""}
    scores,components=summarize(result,old)
    save_csv(args.output/"Figaro_pRF_area_crossed_scores.csv",scores)
    save_csv(args.output/"Figaro_pRF_area_decomposition.csv",components)
    save_csv(args.output/"Figaro_pRF_area_mask_summary.csv",summarize_geometry(areas))
    save_csv(args.output/"Figaro_pRF_gaussian_changes.csv",field_comparison)
    matched=np.array([r["matched"] for r in field_comparison])
    shifts=np.array([r["shift_px"] for r in field_comparison])
    print("Different winning fields:",int((matched==0).sum()),"/",len(matched),
          "median center shift",np.median(shifts),flush=True)
    for r in scores:
        if r["metric"]=="target-minus-distractor":
            print(r["gaussian_selection"],r["divisor"],
                  *(round(100*r[q],2) for q in ("value","ci_low","ci_high")),flush=True)
    for r in components:
        if r["metric"]=="target-minus-distractor":
            print(r["component"],*(round(100*r[q],2) for q in ("value","ci_low","ci_high")),flush=True)


if __name__=="__main__":
    main()
