"""Reactive-site electronic and steric descriptors from reproducible RDKit conformers."""

from functools import lru_cache
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdEHTTools

from .condition_profiles import reactive_atom


def conformers(mol):
    settings = AllChem.ETKDGv3()
    settings.randomSeed = 713
    settings.pruneRmsThresh = .30
    settings.numThreads = 1
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=6, params=settings))
    if not ids:
        settings.useRandomCoords = True
        ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=6, params=settings))
    if not ids:
        raise ValueError('ETKDG could not generate a conformer')
    if AllChem.MMFFHasAllMoleculeParams(mol):
        optimized = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=400, mmffVariant='MMFF94s')
    else:
        optimized = AllChem.UFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=400)
    energies = np.array([e for _, e in optimized])
    return ids, energies


def electronic(mol, idx, conformer):
    valid, result = rdEHTTools.RunMol(mol, confId=int(conformer))
    if not valid:
        raise ValueError('Extended Hueckel calculation failed')
    charge = result.GetAtomicCharges()
    orbital = result.GetOrbitalEnergies()
    population = result.GetReducedChargeMatrix()[idx]
    homo = (result.numElectrons - 1) // 2
    occupied = np.arange(max(0, homo-3), homo+1)
    vacant = np.arange(homo+1, min(homo+5, len(orbital)))
    if not len(vacant):
        raise ValueError('No virtual frontier orbitals')
    neighbors = [n.GetIdx() for n in mol.GetAtomWithIdx(idx).GetNeighbors() if n.GetAtomicNum()>1]
    local = charge[neighbors] if neighbors else np.array([0.])
    donor = np.average(population[occupied], weights=np.exp(orbital[occupied]-orbital[homo]))
    acceptor = np.average(population[vacant], weights=np.exp(orbital[homo+1]-orbital[vacant]))
    return [charge[idx], np.mean(local), np.min(local), np.max(local), orbital[homo], orbital[homo+1],
            orbital[homo+1]-orbital[homo], population[homo], population[homo+1], donor, acceptor]


@lru_cache(maxsize=1)
def sphere():
    i = np.arange(192) + .5
    z = 1 - 2*i/len(i)
    theta = np.pi*(3-np.sqrt(5))*i
    return np.column_stack((np.sqrt(1-z*z)*np.cos(theta),np.sqrt(1-z*z)*np.sin(theta),z))


def accessibility(mol, idx, role, conformer):
    coords = mol.GetConformer(int(conformer)).GetPositions()
    offset = coords - coords[idx]
    # Define a local frame on the molecule so the direction grid is invariant to rigid rotation.
    refs = [a.GetIdx() for a in mol.GetAtomWithIdx(idx).GetNeighbors()]
    u = offset[refs[0]] / np.linalg.norm(offset[refs[0]])
    v = offset[refs[1]] - u * np.dot(offset[refs[1]], u)
    v /= np.linalg.norm(v)
    directions = sphere() @ np.stack((u, v, np.cross(u,v)))
    if role == 'acid':
        oxygen = next(b.GetOtherAtomIdx(idx) for b in mol.GetAtomWithIdx(idx).GetBonds()
                      if b.GetBondTypeAsDouble()==2 and b.GetOtherAtom(mol.GetAtomWithIdx(idx)).GetSymbol()=='O')
        cos = directions @ offset[oxygen] / np.linalg.norm(offset[oxygen])
        directions = directions[(cos >= np.cos(np.deg2rad(125))) & (cos <= np.cos(np.deg2rad(90)))]
    heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum()>1 and a.GetIdx()!=idx]
    positions = offset[[a.GetIdx() for a in heavy]]
    radii = np.array([Chem.GetPeriodicTable().GetRvdw(a.GetAtomicNum()) for a in heavy])
    path = directions[:,None,:] * np.array([2.6,3.1,3.7,4.4])[None,:,None]
    clear = (np.linalg.norm(path[:,:,None,:]-positions[None,None,:,:],axis=-1)-radii).min(axis=(1,2))
    dist = np.linalg.norm(positions,axis=1)
    topological = Chem.GetDistanceMatrix(mol)[idx]
    hetero = [np.linalg.norm(offset[a.GetIdx()]) for a in heavy
              if a.GetSymbol() in ('N','O','S') and topological[a.GetIdx()]>2]
    return [np.mean(clear>.35),np.mean(clear>.8),np.max(clear),np.quantile(clear,.8),
            np.sum(dist<3.5),np.sum(dist<5),min(hetero+[8.])]


def descriptors(smiles, role):
    original = Chem.MolFromSmiles(smiles)
    idx = reactive_atom(original, role).GetIdx()
    mol = Chem.AddHs(original)
    ids, energies = conformers(mol)
    stable = np.argsort(energies, kind='stable')
    lowest = ids[int(stable[0])]
    electrons = electronic(mol, idx, lowest)
    access = np.array([accessibility(mol,idx,role,i) for i in ids])
    weights = np.exp(-np.minimum(energies-energies.min(),100)/.593)
    sterics = np.r_[np.average(access,axis=0,weights=weights), access.max(axis=0)-access.min(axis=0)]
    if not np.isfinite([*electrons,*sterics]).all():
        raise ValueError(f'Non-finite descriptors for {smiles}')
    return {'electronic':list(map(float,electrons)),'steric':sterics.tolist(),'conformers':len(ids)}
