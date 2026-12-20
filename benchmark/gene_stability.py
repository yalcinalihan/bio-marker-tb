"""Compute selection stability without fitting models or loading expression data."""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd

COHORTS = ("acs","gc6_74","leicester","brazil")
METHODS = ("lasso","elastic_net")
SIZES = (5,10,20,50)

def overlap(a,b,p):
    a,b=set(a),set(b); n=len(a&b); union=len(a|b)
    if not union:
        j=None
    else:
        j=n/union
    expected=len(a)*len(b)/p
    return dict(n_a=len(a),n_b=len(b),intersection=n,jaccard=j,
                expected_intersection_uniform=expected)

def stability(sets,p):
    """Chance-corrected Nogueira-style stability using sample variance, ddof=1."""
    m=len(sets)
    if m < 2:
        return None
    counts={}
    for panel in sets:
        for gene in panel:
            counts[gene]=counts.get(gene,0)+1
    mean_k=sum(map(len,sets))/m
    rate=mean_k/p
    if rate==0 or rate==1:
        return None
    v=sum((c/m)*(1-c/m)*m/(m-1) for c in counts.values())/p
    return 1-v/(rate*(1-rate))

def fold_sets(records,table,experiment,universe):
    """Validate one set per successful fold, including truly empty native panels."""
    panels={}
    for r in records:
        k=r.get("panel_size") if experiment=="matched" else None
        key=(r["cohort"],r["method"],k)
        if key in panels:
            raise ValueError(f"Duplicate experiment record {key}")
        sub=table[(table.cohort==key[0])&(table.method==key[1])]
        if k is not None:
            sub=sub[sub.panel_size==k]
        sets={}
        assert len(r["folds"])==5 and {f["fold"] for f in r["folds"]}==set(range(5))
        for f in r["folds"]:
            if experiment=="matched" and f["status"]!="ok":
                assert sub[sub.fold==f["fold"]].empty
                continue
            part=sub[sub.fold==f["fold"]]
            genes=set(part.gene)
            assert len(part)==len(genes)==f["n_genes"] and genes<=universe
            sets[f["fold"]]=genes
        assert set(sub.fold)<=set(sets)
        panels[key]=sets
    return panels

def analyze_folds(panels,experiment,p):
    summaries=[]; freq=[]; pairs=[]
    for (cohort,method,k),sets in panels.items():
        m=len(sets); complete=m==5
        base=dict(experiment=experiment,cohort=cohort,method=method,panel_size=k,completed_folds=m,complete=complete)
        counts={}
        for gset in sets.values():
            for gene in gset:
                counts[gene]=counts.get(gene,0)+1
        for gene,n in sorted(counts.items(),key=lambda t:(-t[1],t[0])):
            freq.append(dict(base,gene=gene,selected_folds=n,selection_frequency=n/m))
        local=[]
        for (f,a),(g,b) in itertools.combinations(sets.items(),2):
            row=dict(base,fold_a=f,fold_b=g,**overlap(a,b,p))
            pairs.append(row)
            if row["jaccard"] is not None: local.append(row["jaccard"])
        summaries.append(dict(base,mean_genes=float(np.mean([len(s) for s in sets.values()])) if m else None,
            unique_genes=len(counts),genes_all_5_folds=sum(n==5 for n in counts.values()) if complete else None,
            genes_at_least_4_folds=sum(n>=4 for n in counts.values()) if complete else None,
            mean_jaccard=float(np.mean(local)) if complete and local else None,
            defined_pairs=len(local),chance_corrected_stability=stability(list(sets.values()),p) if complete else None))
    return summaries,freq,pairs

def between_methods(panels,p,methods=METHODS):
    rows=[]
    for cohort in COHORTS:
        for k in SIZES:
            for ma,mb in itertools.combinations(methods,2):
                a=panels[(cohort,ma,k)]
                b=panels[(cohort,mb,k)]
                for f in range(5):
                    row=dict(cohort=cohort,panel_size=k,fold=f,method_a=ma,method_b=mb,
                             status="ok" if f in a and f in b else "infeasible")
                    if row["status"]=="ok":
                        row.update(overlap(a[f],b[f],p))
                    rows.append(row)
    return rows

def cross_source(table,records,universe,methods=METHODS):
    """One panel per training source, never count the three target tests as three selections."""
    assert not table.duplicated(["source","method","panel_size","gene"]).any()
    panels={}
    for source,method,k in itertools.product(COHORTS,methods,SIZES):
        states=[r["status"] for r in records if (r["source"],r["method"],r["panel_size"])==(source,method,k)]
        assert len(states)==3 and len(set(states))==1
        sub=table[(table.source==source)&(table.method==method)&(table.panel_size==k)]
        genes=set(sub.gene)
        if states[0]=="ok":
            assert len(sub)==len(genes)==k and genes<=universe
            panels[(source,method,k)]=genes
        else:
            assert sub.empty
    pairs=[]; freq=[]; summaries=[]
    for method,k in itertools.product(methods,SIZES):
        available={c:panels[(c,method,k)] for c in COHORTS if (c,method,k) in panels}
        m=len(available); counts={}
        for gset in available.values():
            for gene in gset: counts[gene]=counts.get(gene,0)+1
        for gene,n in sorted(counts.items(),key=lambda t:(-t[1],t[0])):
            freq.append(dict(method=method,panel_size=k,available_sources=m,gene=gene,
                             selected_sources=n,selection_frequency=n/m,
                             sources=";".join(c for c,s in available.items() if gene in s)))
        local=[]
        for a,b in itertools.combinations(COHORTS,2):
            row=dict(method=method,panel_size=k,source_a=a,source_b=b,
                     status="ok" if a in available and b in available else "infeasible")
            if row["status"]=="ok":
                row.update(overlap(available[a],available[b],len(universe)));local.append(row["jaccard"])
            pairs.append(row)
        summaries.append(dict(method=method,panel_size=k,available_sources=m,available_pairs=len(local),
            unique_genes=len(counts),genes_all_4_sources=sum(n==4 for n in counts.values()) if m==4 else None,
            genes_at_least_3_sources=sum(n>=3 for n in counts.values()) if m==4 else None,
            mean_jaccard=float(np.mean(local)) if local else None,
            chance_corrected_stability=stability(list(available.values()),len(universe)) if m==4 else None))
    return summaries,freq,pairs

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--native",type=Path,required=True)
    ap.add_argument("--matched",type=Path,required=True)
    ap.add_argument("--cross",type=Path,required=True)
    ap.add_argument("--gene-universe",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    universe=set(a.gene_universe.read_text().splitlines())
    assert len(universe)==12920
    records=[];tables=[]
    for method in METHODS:
        records+=json.loads((a.native/f"{method}_native_metrics.json").read_text())
        tables.append(pd.read_csv(a.native/f"{method}_selected_genes.csv",dtype={"gene":str}))
    native=fold_sets(records,pd.concat(tables,ignore_index=True),"native",universe)
    assert len(native)==8
    matched=fold_sets(json.loads((a.matched/"glmnet_matched_metrics.json").read_text()),
        pd.read_csv(a.matched/"glmnet_matched_genes.csv",dtype={"gene":str}),"matched",universe)
    assert len(matched)==32
    s1,f1,p1=analyze_folds(native,"native",len(universe))
    s2,f2,p2=analyze_folds(matched,"matched",len(universe))
    s3,f3,p3=cross_source(pd.read_csv(a.cross/"glmnet_cross_cohort_genes.csv",dtype={"gene":str}),
        json.loads((a.cross/"glmnet_cross_cohort_metrics.json").read_text()),universe)
    out={"fold_stability_summary.csv":s1+s2,"fold_gene_frequency.csv":f1+f2,
         "within_method_fold_overlap.csv":p1+p2,"between_method_fold_overlap.csv":between_methods(matched,len(universe)),
         "cross_source_stability_summary.csv":s3,"cross_source_gene_frequency.csv":f3,"cross_source_overlap.csv":p3}
    for name,rows in out.items():
        pd.DataFrame(rows).to_csv(a.output/name,index=False)
        print(f"{name}: {len(rows)} rows",flush=True)
    print("Validated all inputs; stability analysis completed.")
if __name__=="__main__":
    main()
