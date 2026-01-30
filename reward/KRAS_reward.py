import numpy as np
import os
import subprocess
from loguru import logger
from rdkit import Chem
from rdkit.Chem import AllChem
import time
from rdkit.Chem import Descriptors, QED
import os
import sys
from chemtsv2.utils import max_gauss, min_gauss
from rdkit.Chem import RDConfig
sys.path.append(os.path.join(RDConfig.RDContribDir, 'SA_Score'))
import sascorer
import pickle
from reward.docking import calc_affinity

LGB_MODELS_PATH = 'data/model/lgb_models.pickle'
with open(LGB_MODELS_PATH, 'rb') as models:
    lgb_models = pickle.load(models)


def evaluate_smiles(smiles,out_path='./'):
    print(smiles)
    if len(smiles)>500:
        return [0,0,0,0,0,0,0,0,0]
    #增加对得分的过滤，不合理返回none
    # score=np.random.randint(0,10,4)
    # print(smiles,':',score)

    score=[predict_G12D(smiles=smiles,out_path=out_path),predict_G12V(smiles,out_path=out_path),predict_G12C(smiles,out_path=out_path),predict_Wild(smiles,out_path=out_path),
           predict_Permeability(smiles),
           predict_Meta(smiles), predict_Tox(smiles), calculate_qed_score(smiles),
           calculate_radscore(smiles)
           ]

    return score

'''
def predict_EGFR(smiles):


    mol = AllChem.MolFromSmiles(smiles)
    try:
        a = AllChem.GetMorganFingerprintAsBitVect(mol, 2, 2048)
        fp = [a]

        raw = lgb_models['EGFR'].predict(fp)[0]
    except Exception as e:
        print('fail to evaluate {} on EGFR'.format(smiles))
        print(e)
        raw=0
    raw=max_gauss(raw,a=1,mu=9,sigma=3)
    return raw
'''
def predict_G12D(smiles,out_path='./'):
    score=calc_affinity(smiles,name_protein='7RPZ',dir_out=out_path)
    if score<0:
        score=0
    else:
        score=max_gauss(score,a=1,mu=15,sigma=5)
        score=score
    return score
def predict_G12C(smiles,out_path='./'):
    score=calc_affinity(smiles,name_protein='6OIM',dir_out=out_path)
    if score<0:
        score=0
    else:
        score=min_gauss(score,a=1,mu=6,sigma=3)
        score=score
    return score
def predict_G12V(smiles,out_path='./'):
    score=calc_affinity(smiles,name_protein='8AZZ',dir_out=out_path)
    if score<0:
        score=0
    else:
        score=max_gauss(score,a=1,mu=15,sigma=5)
        score=score
    return score
def predict_Wild(smiles,out_path='./'):
    score=calc_affinity(smiles,name_protein='6MBT',dir_out=out_path)
    if score<0:
        score=0
    else:
        score=min_gauss(score,a=1,mu=6,sigma=3)
        score=score
    return score
def predict_Solubility(smiles):


    mol = AllChem.MolFromSmiles(smiles)
    try:
        a = AllChem.GetMorganFingerprintAsBitVect(mol, 2, 2048)
        fp = [a]

        raw = lgb_models['Sol'].predict(fp)[0]
    except Exception as e:
        print('fail to evaluate {} on EGFR'.format(smiles))
        print(e)
        raw=0
    raw=max_gauss(raw,a=1,mu=0.3,sigma=1.7)
    return raw
def predict_Permeability(smiles):


    mol = AllChem.MolFromSmiles(smiles)
    try:
        a = AllChem.GetMorganFingerprintAsBitVect(mol, 2, 2048)
        fp = [a]

        raw = lgb_models['Perm'].predict(fp)[0]
    except Exception as e:
        print('fail to evaluate {} on EGFR'.format(smiles))
        print(e)
        raw=0
    raw=max_gauss(raw,a=1,mu=1.8,sigma=0.5)
    return raw
def predict_Meta(smiles):


    mol = AllChem.MolFromSmiles(smiles)
    try:
        a = AllChem.GetMorganFingerprintAsBitVect(mol, 2, 2048)
        fp = [a]

        raw = lgb_models['Meta'].predict(fp)[0]
    except Exception as e:
        print('fail to evaluate {} on EGFR'.format(smiles))
        print(e)
        raw=0
    raw=max_gauss(raw,a=1,mu=110,sigma=32)
    return raw
def predict_Tox(smiles):


    mol = AllChem.MolFromSmiles(smiles)
    try:
        a = AllChem.GetMorganFingerprintAsBitVect(mol, 2, 2048)
        fp = [a]

        raw = lgb_models['Tox'].predict(fp)[0]
    except Exception as e:
        print('fail to evaluate {} on EGFR'.format(smiles))
        print(e)
        raw=0
    raw=min_gauss(raw,a=1,mu=1.4,sigma=1)
    return raw


def calculate_radscore(smiles):
    # molecule = Chem.MolFromSmiles(mol)
    # sa_score = rdMolDescriptors.SyntheticAccessibility(molecule)
    try:
        m = Chem.MolFromSmiles(smiles)
        sa_score = sascorer.calculateScore(m)

    except Exception as e:
        print('fail to evaluate {} on SA'.format(smiles))
        print(e)
        sa_score = 10
    return (10.0 - sa_score) / 9.0


def calculate_qed_score(smiles):
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is not None:
        qed_score = QED.qed(molecule)
        return qed_score
    else:
        return 0
def predict_ERBB2(smiles):

    mol = AllChem.MolFromSmiles(smiles)
    try:
        a = AllChem.GetMorganFingerprintAsBitVect(mol, 2, 2048)
        fp = [a]

        raw = lgb_models['ERBB2'].predict(fp)[0]
    except Exception as e:
        print('fail to evaluate {} on ERBB2'.format(smiles))
        print(e)
        raw=0
    return raw





