"""Run the predeclared Astra mechanism iterations using substrate-disjoint training folds."""

import argparse
import csv
import gzip
import json
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from threadpoolctl import threadpool_limits

from .dataset import Case
from .scoring import evaluate, median_predictions, score_summary
from skills.amide_coupling import astra
from skills.amide_coupling.condition_profiles import Molecules, ROLES
from skills.amide_coupling.mechanism import MechanismFit
from skills.amide_coupling.predict import DATA, ROOT, load, sha256


RUN = DATA / 'astra-mechanism-series'
REPORT = ROOT / 'reports' / 'astra-mechanism-series'
START = ROOT / 'reports' / 'astra-amide-v2'
OLD_RUN = DATA / 'astra-skill-v2'
PROTOCOL = REPORT / 'protocol.json'
POSITIVE_WEIGHTS = (.25, .5, .75, 1.)


def read_json(path):
    if path.suffix == '.gz':
        with gzip.open(path, 'rt', encoding='utf-8') as handle:
            return json.load(handle)
    return json.loads(path.read_text(encoding='utf-8'))


def read_values(path):
    open_file = gzip.open if path.suffix == '.gz' else open
    with open_file(path,'rt',encoding='utf-8-sig',newline='') as f:
        return {r['case_id']:float(r['predicted_yield_pct']) for r in csv.DictReader(f)}


def write_values(path, values):
    if not values or not all(np.isfinite(v) and 0<=v<=100 for v in values.values()):
        raise ValueError('Incomplete or invalid prediction values')
    path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_suffix('.tmp')
    with temporary.open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['case_id','predicted_yield_pct'])
        writer.writerows((k,values[k]) for k in sorted(values))
    temporary.replace(path)


def folds(groups):
    identities={p:tuple(Chem.MolToSmiles(Chem.MolFromSmiles(rows[0][role+'_smiles'])) for role in ROLES)
                for p,rows in groups.items()}
    molecules=sorted({s for pair in identities.values() for s in pair})
    random.Random(42).shuffle(molecules)
    ix={s:i%4 for i,s in enumerate(molecules)}
    output=[]
    for a in range(4):
        for b in range(4):
            held=[p for p,(m,n) in identities.items() if ix[m]==a and ix[n]==b]
            excluded={m for m,n in identities.values() if ix[m]==a} | {n for m,n in identities.values() if ix[n]==b}
            fitted=[p for p,ss in identities.items() if excluded.isdisjoint(ss)]
            if held:
                assert {s for p in held for s in identities[p]}.isdisjoint(s for p in fitted for s in identities[p])
                output.append((a,b,fitted,held))
    if {p for _,_,_,held in output for p in held} != groups.keys():
        raise ValueError('Missing held training pairs')
    return output


def features(split, stage):
    replay=REPORT/'features'/f'{split}.json.gz'
    if replay.exists():
        return read_json(replay)
    paths={'conditions':RUN/'features'/f'conditions_{split}.json'}
    if stage>=2:
        paths['geometry']=RUN/'features'/f'geometry_{split}.json'
    if stage>=3:
        paths['pairs']=RUN/'features'/f'pairs_{split}.json'
    output={k:read_json(p) for k,p in paths.items()}
    if split=='cross':
        output['sites']=read_json(RUN/'features'/'sites_cross.json')
    else:
        cache_name='validation' if split=='train' else split
        output['sites']=read_json(START/f'{cache_name}-astra.json.gz')['sites']
    return output


def make_cases(groups):
    return {p:[Case(*(r[k] for k in ('case_id','pair_id','amine_smiles','acid_smiles','condition_id','condition_smiles')),
                    float(r['yield_pct']),tuple(map(int,r['source_indices'].split('|')))) for r in rows]
            for p,rows in groups.items()}


def score_cases(cases,predictions,ref):
    if any(c.case_id not in predictions for c in cases):
        raise ValueError('Forecast coverage mismatch')
    result=evaluate(cases,predictions)
    return score_summary(result,evaluate(cases,ref))


def mix(first, second, weight):
    if first.keys()!=second.keys():
        raise ValueError('Blend case IDs differ')
    return {k:(1-weight)*v+weight*second[k] for k,v in first.items()}


def start_oof():
    shared=REPORT/'start-oof.csv.gz'
    return read_values(shared if shared.exists() else OLD_RUN/'predictions'/'train'/'hybrid.csv')


class Development:
    def __init__(self):
        _,self.training=load(DATA/'train.csv')
        _,self.validation=load(DATA/'validation_inputs.csv')
        self.partitions=folds(self.training)
        all_cases=make_cases(self.training)
        self.groups,self.reference={},{}
        for a,b,fit,held in self.partitions:
            group=[c for p in held for c in all_cases[p]]
            self.groups[a,b]=group
            self.reference.update(median_predictions([c for p in fit for c in all_cases[p]],group))
        self.off=[case for (a,b),cs in self.groups.items() if a!=b for case in cs]
        self.diag=[case for (a,b),cs in self.groups.items() if a==b for case in cs]
        self.start=start_oof()
        if {c.case_id for c in self.diag}!=self.start.keys() or len(self.off)!=11269:
            raise ValueError('The calibration cases differ from the frozen start')
        self.policy=read_json(PROTOCOL)
        self.state_path=RUN/'trajectory.json'
        self.state=read_json(self.state_path) if self.state_path.exists() else {
            'protocol_sha256':sha256(PROTOCOL),'incumbent':0,'misses':0,'rounds':[]}
        if self.state['protocol_sha256']!=sha256(PROTOCOL):
            raise ValueError('The registered development protocol changed')

    def branch(self,stage):
        f=features('train',stage)
        molecules=Molecules(self.training,f['sites'])
        raw={}
        for a,b,fitting,held in self.partitions:
            if a==b:
                continue
            model=MechanismFit(self.training,fitting,held,molecules,f,stage)
            for name,arr in model.predict().items():
                raw.setdefault(name,{}).update(zip(model.case_ids,arr))
        cv={name:score_cases(self.off,v,self.reference)['score'] for name,v in raw.items()}
        chosen=max(cv,key=cv.get)
        oof={}
        for a,b,fitting,held in self.partitions:
            if a!=b:
                continue
            model=MechanismFit(self.training,fitting,held,molecules,f,stage)
            arr=model.predict([chosen])[chosen]
            oof.update(zip(model.case_ids,arr))
        return chosen,cv,oof

    def apply_anchor(self,fold=None):
        values=self.start
        for row in self.state['rounds']:
            if row['promoted']:
                w=row['weight'] if fold is None else row['fold_weights'][str(fold)]
                branch=read_values(RUN/f"round-{row['round']}"/'oof-branch.csv')
                values=mix(values,branch,w)
        return values

    def calibrate(self,raw):
        anchor=self.apply_anchor()
        def selection(cases,prior):
            return max(POSITIVE_WEIGHTS,key=lambda w:score_cases(cases,mix(prior,raw,w),self.reference)['score'])
        weight=selection(self.diag,anchor)
        local, pooled, cross_anchor, diagnostic = {}, {}, {}, []
        for j in range(4):
            held=self.groups[j,j]
            other=[c for i in range(4) if i!=j for c in self.groups[i,i]]
            prior=self.apply_anchor(j)
            w=selection(other,prior)
            local[str(j)]=w
            pred=mix(prior,raw,w)
            pooled.update({c.case_id:pred[c.case_id] for c in held})
            cross_anchor.update({c.case_id:prior[c.case_id] for c in held})
            diagnostic.append(score_cases(held,pred,self.reference)['score']-score_cases(held,prior,self.reference)['score'])
        cross=score_cases(self.diag,pooled,self.reference)
        return weight,local,cross,diagnostic,score_cases(self.diag,cross_anchor,self.reference)

    def step(self,stage):
        prior_stage=self.state['incumbent']
        val_anchor=read_values(RUN/f'round-{prior_stage}'/'validation.csv' if prior_stage else START/'validation.csv')
        chosen,cv,raw=self.branch(stage)
        weight,fold_weights,cross,diagnostic,cross_old=self.calibrate(raw)
        val_raw=raw_predict(self.training,self.validation,features('validation',stage),stage,chosen)
        candidate=mix(val_anchor,val_raw,weight)
        location=RUN/f'round-{stage}'
        write_values(location/'oof-branch.csv',raw)
        write_values(location/'validation.csv',candidate)
        val=official('validation',location/'validation.csv',location/'score')
        incumbent_score=(self.state['rounds'][prior_stage-1]['validation']['score'] if prior_stage else self.policy['starting_score'])
        delta=round(val['score']-incumbent_score,4)
        promoted=delta>=self.policy['promotion_gain_points']
        row={'round':stage,'anchor':prior_stage,'chosen':chosen,'training_grid_scores':cv,'weight':weight,'fold_weights':fold_weights,
             'oof_crossfit':cross,'oof_anchor':cross_old,'fold_delta':diagnostic,'validation':val,'delta':delta,'promoted':promoted}
        self.state['rounds'].append(row)
        self.state['incumbent']=stage if promoted else prior_stage
        self.state['misses']=0 if promoted else self.state['misses']+1
        self.state['stopped']=self.state['misses']>=self.policy['patience_rounds']
        astra.save_json(self.state_path,self.state)
        print(f"round={stage} selected={chosen} weight={weight} trainingOOF={cross['score']} "
              f"validation={val['score']} delta={delta:+.4f} promoted={promoted} misses={self.state['misses']}",flush=True)

    def run(self,end):
        for stage in range(len(self.state['rounds'])+1,min(end,len(self.policy['rounds']))+1):
            if self.state.get('stopped'):
                break
            self.step(stage)


def raw_predict(training,query,f,stage,config):
    groups=training|query
    if len(groups)!=len(training)+len(query):
        raise ValueError('Duplicate substrate-pair ID across data splits')
    molecules=Molecules(groups,f['sites'])
    model=MechanismFit(groups,list(training),list(query),molecules,f,stage)
    return dict(zip(model.case_ids,model.predict([config])[config]))


def official(split, submission, output):
    args=[sys.executable,'-m','benchmark','score',str(submission),'--split',split,'--name',submission.parent.name,'--output-dir',str(output)]
    result=json.loads(subprocess.check_output(args,cwd=ROOT,text=True))
    if result['coverage']['percent']!=100:
        raise ValueError(f'Partial {split} scoring')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through',type=int,default=5)
    args=parser.parse_args()
    with threadpool_limits(limits=1):
        Development().run(args.through)
