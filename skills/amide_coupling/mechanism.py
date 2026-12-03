"""Fit mechanistic amide-coupling condition profiles with training-only yield data."""

from collections import Counter
from itertools import product

import numpy as np
from scipy.linalg import eigh, solve

from .condition_profiles import ProfileFit, ROLES, complete_profiles, rbf, transform
from .mechanism_priors import CONDITION_TRAITS, PAIR_TRAITS, PATHWAYS, condition_key, pair_key


RIDGES = (.15, .8, 3.)
SCALES = ('raw', 'arcsine', 'logit')


def unit_rows(matrix):
    return matrix / np.maximum(np.linalg.norm(matrix, axis=1, keepdims=True), 1e-12)


def standardize(data, training):
    values=data[training]
    return np.clip((data-values.mean(axis=0))/np.maximum(values.std(axis=0),1e-6),-4,4)


def recipe_kernel(recipes, chemistry, n):
    fragments=[set(s.split('.')) for s in recipes]
    counts=Counter(x for parts in fragments[:n] for x in parts)
    names=sorted(set().union(*fragments))
    vectors=np.array([[(1+np.log((1+n)/(1+counts[x]))) if x in f else 0 for x in names] for f in fragments])
    components=unit_rows(vectors)
    pathways=unit_rows(chemistry[:,:len(PATHWAYS)])
    electronic=rbf(chemistry,np.arange(n),width=0.8)
    return (.30*np.eye(len(recipes))+.20*components@components.T+.25*pathways@pathways.T+.25*electronic)


def site_values(groups, order, role, chemistry, fields):
    return np.array([[chemistry[role][groups[p][0][role+'_smiles']][k] for k in fields] for p in order],dtype=float)/100


class MechanismFit:
    def __init__(self, groups, fitting, query, molecules, features, stage):
        self.groups, self.fitting, self.query = groups, list(fitting), list(query)
        self.n=len(fitting)
        self.stage=stage
        self.source=ProfileFit(groups,fitting,query,molecules)
        self.case_ids=self.source.case_ids
        self.order=self.fitting+self.query
        known=self.source.conditions
        recipes_by_id={r['condition_id']:r['condition_smiles'] for p in self.order for r in groups[p]}
        self.conditions=known+sorted(recipes_by_id.keys()-set(known))
        self.m=len(known)
        self.conditions_index={c:i for i,c in enumerate(self.conditions)}
        recipes=[recipes_by_id[c] for c in self.conditions]
        desc=[features['conditions'][condition_key(s)] for s in recipes]
        self.reagents=np.array([[d[k] for k in (*PATHWAYS,*CONDITION_TRAITS)] for d in desc],dtype=float)/100
        self.kc=recipe_kernel(recipes,self.reagents,self.m)
        self.amine=site_values(groups,self.order,'amine',features['sites'],
                               ('nucleophilicity','steric_shielding','delocalization','basicity','selectivity_risk','activation_dependence'))
        self.acid=site_values(groups,self.order,'acid',features['sites'],
                              ('acyl_electrophilicity','steric_shielding','acidity','activation_dependence','selectivity_risk','heteroatom_binding'))
        roles=[]
        self.electronic={}
        self.steric={}
        for role in ROLES:
            indices=self.source.indices[role]
            kernels=self.source.role_kernels[role]
            kernel=(.5*kernels['astra_site']+.5*kernels['astra_properties'])[np.ix_(indices,indices)]
            if self.stage>=2:
                values=[features['geometry'][role][groups[p][0][role+'_smiles']] for p in self.order]
                electric=np.array([v['electronic'] for v in values])
                self.electronic[role]=standardize(electric,slice(0,self.n))
                kernel=.60*kernel+.40*rbf(electric,np.arange(self.n),width=.88)
                if self.stage>=5:
                    steric=np.array([v['steric'] for v in values])
                    self.steric[role]=standardize(steric,slice(0,self.n))
                    kernel=.68*kernel+.32*rbf(steric,np.arange(self.n),width=.88)
            roles.append(kernel)
        ka,kb=roles
        self.kp=.49*ka+.16*kb+.35*ka*kb
        if self.stage>=3:
            records=[features['pairs'][pair_key(groups[p][0]['amine_smiles'], groups[p][0]['acid_smiles'])] for p in self.order]
            self.compat=np.array([[r[k] for k in (*PATHWAYS,*PAIR_TRAITS)] for r in records],dtype=float)/100
            self.kp=.76*self.kp+.24*rbf(self.compat,np.arange(self.n),width=.88)
        self.case_pairs=np.asarray(self.source.pair_indices)
        self.case_cols=np.array([self.conditions_index[r['condition_id']] for p in self.query for r in groups[p]])
        self.design=self.interactions()
        self.matrix=self.source.matrix

    def interactions(self):
        a,b=self.amine,self.acid
        rc=self.reagents
        strength,persist,base,nuc,side,tolerance=rc[:,len(PATHWAYS):].T
        pairs=[a[:,0],a[:,1],a[:,2],a[:,3],a[:,4],a[:,5],b[:,0],b[:,1],b[:,2],b[:,3],b[:,4],b[:,5],a[:,0]*b[:,0],a[:,1]*b[:,1]]
        interactions=[(a[:,0],strength),(a[:,1],tolerance),(a[:,2],strength),(a[:,3],base),
                      (a[:,4],nuc),(b[:,1],tolerance),(a[:,0]*b[:,0],persist),
                      (b[:,2],base),(a[:,5]*b[:,3],strength),(a[:,1]*b[:,1],side)]
        if self.stage>=2:
            e,f=self.electronic['amine'],self.electronic['acid']
            pairs.extend([e[:,0],f[:,0],e[:,9],f[:,10],e[:,4]-f[:,5],e[:,9]*f[:,10]])
            interactions.extend([(e[:,0],base),(f[:,0],strength),(e[:,9],persist),(f[:,10],tolerance)])
        if self.stage>=3:
            compat=self.compat
            for i in range(len(PATHWAYS)):
                interactions.append((compat[:,i],rc[:,i]))
            pairs.extend(compat[:,len(PATHWAYS):].T)
            interactions.extend([(compat[:,-1],strength),(compat[:,-2],side),(compat[:,-3],tolerance)])
        if self.stage>=5:
            x,y=self.steric['amine'],self.steric['acid']
            pairs.extend([x[:,1],y[:,1],x[:,2]*y[:,2],x[:,6],y[:,6]])
            interactions.extend([(x[:,1]*y[:,1],tolerance),(x[:,2],strength),(y[:,2],persist)])
        shape=(len(self.order),len(self.conditions))
        out=[np.ones(shape)]
        out.extend(np.broadcast_to(v[:,None],shape) for v in pairs)
        out.extend(np.broadcast_to(v[None,:],shape) for v in rc.T)
        out.extend(p[:,None]*c[None,:] for p,c in interactions)
        return np.stack(out,axis=2)

    def trend(self, observed):
        n,m=self.n,self.m
        mask=np.isfinite(observed)
        x=self.design[:n,:m][mask]
        weights=np.broadcast_to(1/np.maximum(mask.sum(axis=1,keepdims=True),1),mask.shape)[mask]
        weights=weights/weights.mean()
        xt=x.T*weights
        penalty=np.eye(x.shape[1])*max(3,len(x)*.001)
        penalty[0,0]=0
        parameters=solve(xt@x+penalty,xt@observed[mask],assume_a='pos',check_finite=False)
        return self.design@parameters

    def grids(self, configs=None):
        n,m=self.n,self.m
        kp=self.kp-self.kp[:,:n].mean(axis=1)[:,None]-self.kp[:n,:].mean(axis=0)[None,:]+self.kp[:n,:n].mean()
        lp,up=eigh(kp[:n,:n],check_finite=False)
        lc,uc=eigh(self.kc[:m,:m],check_finite=False)
        grad=np.maximum(lp,0)[:,None]*np.maximum(lc,0)[None,:]
        query=kp[n:,:n]@up
        cond=uc.T@self.kc[:m,:]
        spectra={}
        for kind in SCALES:
            names={reg:f'{kind}_{reg}' for reg in RIDGES}
            chosen=[reg for reg,name in names.items() if configs is None or name in configs]
            if not chosen:
                continue
            observed=transform(self.matrix,kind)
            trend=self.trend(observed)
            residual=complete_profiles(observed)-trend[:n,:m]
            bias=residual.mean(axis=0)
            means=bias
            if len(self.conditions)>m:
                cross=self.kc[m:,:m]**4
                means=np.r_[bias,cross@bias/np.maximum(cross.sum(axis=1),1e-9)]
            residual-=bias
            coeff=up.T@residual@uc
            for reg in chosen:
                prediction=trend[n:]+means+query@(coeff/(grad+reg))@cond
                spectra[names[reg]]=transform(prediction,kind,inverse=True)
        return spectra

    def contrasts(self, configs=None):
        base=self.grids(['arcsine_0.8'])['arcsine_0.8']
        matrix=self.matrix
        available=np.isfinite(matrix)
        coverage=available.sum(axis=0)
        means=np.nanmedian(matrix,axis=0)
        outputs={}
        for power,prior in product((3,7,15),(.25,.6)):
            name=f'contrast_{power}_{prior}'
            if configs is not None and name not in configs:
                continue
            grid=base.copy()
            for i,p in enumerate(self.query):
                candidates=np.array([self.conditions_index[r['condition_id']] for r in self.groups[p]])
                anchors=[j for j in candidates if j<self.m and coverage[j]>=max(3,.55*self.n)]
                anchors.sort(key=lambda j:means[j])
                if not anchors:
                    continue
                anchors=sorted({anchors[round(t*(len(anchors)-1))] for t in (.25,.55,.85)})
                sim=self.kp[self.n+i,:self.n]**power
                deltas=[]; strengths=[]
                for anchor in anchors:
                    mask=available & available[:,anchor,None]
                    w=sim[:,None]*mask
                    diff=np.where(mask,matrix-matrix[:,anchor,None],0)
                    den=w.sum(axis=0)
                    deltas.append(base[i,anchor]+(w*diff).sum(axis=0)/np.maximum(den,1e-12))
                    strengths.append(den)
                strengths=np.array(strengths)
                total=strengths.sum(axis=0)
                estimate=(np.array(deltas)*strengths).sum(axis=0)/np.maximum(total,1e-12)
                grid[i,:self.m]=np.where(total>1e-12,(1-prior)*estimate+prior*base[i,:self.m],base[i,:self.m])
            outputs[name]=np.clip(grid,0,100)
        return outputs

    def predict(self, configs=None):
        grids=self.contrasts(configs) if self.stage==4 else self.grids(configs)
        return {name:grid[self.case_pairs,self.case_cols] for name,grid in grids.items()}
