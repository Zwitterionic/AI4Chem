"""Prepare masked cross-pairs, forecast them under a frozen policy, then score the sealed submissions."""

import argparse
import csv
import gzip
import json
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
from rdkit import Chem
from threadpoolctl import threadpool_limits

from .dataset import INPUT_FIELDS, MANIFEST, load_dataset
from .mechanism_series import (DATA, REPORT, ROOT, RUN, START, features, mix, official, raw_predict, read_json, read_values,
                               write_values)
from .scoring import evaluate, median_predictions, read_predictions, score_summary
from data.download import DESTINATION, EXPECTED_SHA256, sha256
from skills.amide_coupling import astra, mechanism_priors
from skills.amide_coupling.condition_profiles import Molecules, ProfileFit
from skills.amide_coupling.predict import HistoricalData, POLICY, combine, load
from skills.amide_coupling.site_electronics import descriptors


CROSS = RUN/'cross_inputs.csv'
FROZEN = REPORT/'holdout-freeze.json'


def save_gz(path,obj):
    payload=json.dumps(obj,ensure_ascii=False,separators=(',',':')).encode()
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(gzip.compress(payload,mtime=0))


def masked_inputs():
    if not FROZEN.exists() or sha256(DESTINATION)!=EXPECTED_SHA256:
        raise ValueError('Frozen policy and original dataset checksums required')
    holds=read_json(MANIFEST)['holdouts']
    lookup={}
    for split,roles in holds.items():
        for i,k in enumerate(('amine_source_indices','acid_source_indices')):
            for idx in roles[k]:
                lookup[idx,i]=split
    assignments, records={},set()
    with DESTINATION.open(encoding='utf-8-sig',newline='') as f:
        for row in csv.DictReader(f):
            idx=int(row['idx'])
            pair=(row['sub_1_smiles'],row['sub_2_smiles'])
            records.add((*pair,row['condition_SMILES']))
            for i,s in enumerate(pair):
                if (idx,i) in lookup:
                    assignments[s]=lookup[idx,i]
    pairs={p:f'p{i:04d}' for i,p in enumerate(sorted({(a,b) for a,b,c in records}),1)}
    conditions={c:f'c{i:03d}' for i,c in enumerate(sorted({c for a,b,c in records}),1)}
    rows=[]
    for a,b,c in sorted(records):
        if {assignments.get(a),assignments.get(b)}=={'validation','test'}:
            p,j=pairs[a,b],conditions[c]
            rows.append((f'{p}-{j}',p,a,b,j,c))
    CROSS.parent.mkdir(parents=True,exist_ok=True)
    with CROSS.open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f);writer.writerow(INPUT_FIELDS);writer.writerows(rows)
    _,query=load(CROSS)
    _,train=load(DATA/'train.csv')
    names=lambda groups:{Chem.MolToSmiles(Chem.MolFromSmiles(rows[0][r])) for rows in groups.values() for r in ('amine_smiles','acid_smiles')}
    if not names(query).isdisjoint(names(train)):
        raise ValueError('Training molecule found in supplementary holdout')
    manifest_path=DATA/'split_manifest.csv'
    with manifest_path.open() as f:
        excluded={r['case_id'] for r in csv.DictReader(f) if r['split']=='excluded'}
    if not {r[0] for r in rows}<=excluded:
        raise ValueError('A supplementary case was used in a benchmark split')
    print('Masked supplementary inputs:',len(query),'pairs',len(rows),'cases',len(names(query)),'unique substrates',flush=True)


def site_jobs(query,sites):
    jobs,identities=astra.property_jobs(query)
    output=[]
    for prompt,fields in jobs:
        missing=[key for key in fields if identities[key][1] not in sites[identities[key][0]]]
        if not missing:
            continue
        instructions,payload=prompt.rstrip().rsplit('\n\n',1)
        data=json.loads(payload)
        data['molecule_smiles']={k:data['molecule_smiles'][k] for k in missing}
        output.append((instructions+'\n\n'+astra.compact(data)+'\n',{k:fields[k] for k in missing}))
    return output,identities


def save_submission(path,values):
    if path.is_file():
        earlier=read_values(path)
        if earlier.keys()!=values.keys() or max(abs(earlier[k]-v) for k,v in values.items())>1e-9:
            raise ValueError(f'Replay disagrees with existing submission {path.name}')
        return
    write_values(path,values)


def base_cross():
    train_rows,train=load(DATA/'train.csv')
    query_rows,query=load(CROSS)
    history=HistoricalData(train,query)
    archived=REPORT/'cross-astra.json.gz'
    if archived.is_file():
        replay=read_json(archived)
        if replay['inputs_sha256']!=sha256(CROSS):
            raise ValueError('Supplementary replay inputs changed')
        sites,yp=replay['sites'],replay['retrieval']
    else:
        sites=read_json(START/'validation-astra.json.gz')['sites']
        for role,values in read_json(START/'test-astra.json.gz')['sites'].items():
            sites[role].update(values)
        new,keys=site_jobs(query,sites)
        contexts,_=history.neighbors()
        retrieval=astra.retrieval_jobs(query,contexts)
        print('Cross requests, site batches:',len(new),'retrieval batches:',len(retrieval),flush=True)
        with ThreadPoolExecutor(max_workers=10) as pool:
            results=list(pool.map(lambda job:astra.fetch(job,RUN/'api'/'cross'),new+retrieval))
        for job in results[:len(new)]:
            for key,value in job.items():
                role,s=keys[key]
                sites[role][s]=value
        by_pair={p:v for job in results[len(new):] for p,v in job.items()}
        yp={r['case_id']:by_pair[p][r['condition_id']] for p,rs in query.items() for r in rs}
        save_gz(RUN/'features'/'cross-astra.json.gz',{'model':astra.MODEL,'inputs_sha256':sha256(CROSS),'sites':sites,'retrieval':yp})
    astra.save_json(RUN/'features'/'sites_cross.json',sites)
    groups=train|query
    fit=ProfileFit(groups,list(train),list(query),Molecules(groups,sites))
    models=fit.predict(POLICY['profile_members'])
    trend=dict(zip(fit.case_ids,np.mean([models[k] for k in POLICY['profile_members']],axis=0)))
    forecast=combine(query,trend,yp,history.regression(train_rows,query_rows))
    save_submission(RUN/'verification'/'cross-start.csv',forecast)
    print('Complete:',len(forecast),'supplementary start forecasts',flush=True)


def calculate_site(item):
    role,s=item
    return role,s,descriptors(s,role)


def cross_features():
    _,query=load(CROSS)
    archived=REPORT/'features'/'cross.json.gz'
    if archived.exists():
        return
    train=read_json(RUN/'features'/'conditions_train.json')
    cond=mechanism_priors.estimate(query,'conditions',train,RUN/'api'/'conditions',workers=4)
    astra.save_json(RUN/'features'/'conditions_cross.json',cond)
    geo=read_json(RUN/'features'/'geometry_validation.json')
    jobs=sorted({(r,rows[0][r+'_smiles']) for rows in query.values() for r in geo if rows[0][r+'_smiles'] not in geo[r]})
    with ProcessPoolExecutor(max_workers=4) as pool:
        for role,s,desc in pool.map(calculate_site,jobs):
            geo[role][s]=desc
    astra.save_json(RUN/'features'/'geometry_cross.json',geo)
    print('New supplementary electronic structures:',len(jobs),flush=True)


def forecast():
    decision=read_json(FROZEN)
    if (decision['incumbent_round'],decision['supplementary_exploratory_round'])!=(0,2):
        raise ValueError('Unexpected frozen model for this verification')
    _,train=load(DATA/'train.csv')
    _,query=load(CROSS)
    candidate=raw_predict(train,query,features('cross',2),2,decision['candidate_model'])
    first=read_values(RUN/'verification'/'cross-start.csv')
    save_submission(RUN/'verification'/'cross-round2.csv',mix(first,candidate,decision['candidate_weight']))
    files=[RUN/'verification'/s for s in ('cross-start.csv','cross-round2.csv')]
    files+=[START/'test.csv',CROSS,FROZEN]
    record={str(p.relative_to(ROOT)):sha256(p) for p in files}
    lock=RUN/'verification'/'prediction-lock.json'
    if lock.exists() and read_json(lock)!=record:
        # A replay may differ at machine precision. Keep the original scored record immutable.
        raise ValueError('One or more sealed submissions changed')
    astra.save_json(lock,record)
    print('Sealed all verification submissions',flush=True)


def hits(pairs):
    return {'pairs':len(pairs),'recommended_at_least_70':sum(float(r[6])>=70 for r in pairs),
            'available_at_least_70':sum(float(r[5])>=70 for r in pairs),
            'within_5_pp_of_best':sum(float(r[4])<=5 for r in pairs)}


def boot(groups, evals, reference):
    ids=sorted(groups)
    def losses(obj):
        lookup={r[0]:[r[3],r[4]] for r in obj.pair_rows}
        return np.array([lookup[p] for p in ids])
    n=10000
    rng=np.random.default_rng(42)
    weights=np.ones((n,len(ids)))
    for role in ('amine_smiles','acid_smiles'):
        levels,ind=np.unique([groups[p][0][role] for p in ids],return_inverse=True)
        weights*=rng.multinomial(len(levels),np.full(len(levels),1/len(levels)),size=n)[:,ind]
    weights=weights[weights.sum(axis=1)>0]
    weights/=weights.sum(axis=1,keepdims=True)
    ref=weights@losses(reference)
    def score(obj):
        cur=weights@losses(obj)
        rate=np.divide(cur,2*ref,out=np.full_like(ref,np.inf),where=ref>0)
        return np.where((ref==0)&(cur==0),1,np.maximum(0,1-rate))@np.array([60,40])
    changes=score(evals[1])-score(evals[0])
    return {'draws':n,'nonempty':len(changes),'seed':42,'delta_interval_95':np.quantile(changes,[.025,.975]).tolist()}


def assess():
    path=RUN/'verification'/'prediction-lock.json'
    if any(sha256(ROOT/p)!=value for p,value in read_json(path).items()):
        raise ValueError('Submission changed after freeze')
    data=load_dataset(DESTINATION)
    _,groups=load(CROSS)
    ids={r['case_id'] for rows in groups.values() for r in rows}
    samples=[c for c in data.splits['excluded'] if c.case_id in ids]
    if len(samples)!=len(ids):
        raise ValueError('Missing cross labels')
    reference=evaluate(samples,median_predictions(data.splits['train'],samples))
    result={'cross':{},'official_test':{},'validation':{}}
    evaluated=[]
    for name in ('start','round2'):
        predictions,invalid,_=read_predictions(RUN/'verification'/f'cross-{name}.csv',samples)
        ev=evaluate(samples,predictions,invalid)
        result['cross'][name]={'scorecard':score_summary(ev,reference),'hits':hits(ev.pair_rows)}
        evaluated.append(ev)
    result['cross']['retained_round']=0
    result['cross']['exploratory_delta_bootstrap']=boot(groups,evaluated,reference)
    for split in ('validation','test'):
        subset=data.splits[split]
        paths=[(0,START/f'{split}.csv')]
        if split=='validation':
            state=read_json(RUN/'trajectory.json')
            paths.extend((r['round'],RUN/f"round-{r['round']}"/'validation.csv') for r in state['rounds'])
        target='official_test' if split=='test' else split
        for stage,p in paths:
            predictions,invalid,_=read_predictions(p,subset)
            ev=evaluate(subset,predictions,invalid)
            ref=evaluate(subset,median_predictions(data.splits['train'],subset))
            result[target][str(stage)]={'scorecard':score_summary(ev,ref),'hits':hits(ev.pair_rows)}
    result['official_test']['retained_round']=0
    result['official_test']['retained_minus_start']=0.0
    result['official_test']['identical_predictions']=True
    astra.save_json(RUN/'verification'/'outcomes.json',result)
    for k in ('start','round2'):
        row=result['cross'][k]
        print('Supplementary',k,row['scorecard']['score'],row['hits'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    actions={'mask':masked_inputs,'base':base_cross,'features':cross_features,'forecast':forecast,'assess':assess}
    p.add_argument('action',choices=tuple(actions))
    a=p.parse_args()
    with threadpool_limits(limits=1):
        actions[a.action]()
