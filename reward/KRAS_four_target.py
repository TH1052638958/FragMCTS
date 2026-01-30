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


def evaluate_smiles(smiles,out_path='./'):
    print(smiles)
    if len(smiles)>500:
        return [0,0,0,0]
    #增加对得分的过滤，不合理返回none
    # score=np.random.randint(0,10,4)
    # print(smiles,':',score)

    score=[predict_G12D(smiles=smiles,out_path=out_path),predict_G12V(smiles,out_path=out_path),predict_G12C(smiles,out_path=out_path),predict_Wild(smiles,out_path=out_path)]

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





