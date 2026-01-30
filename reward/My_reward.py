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

LGB_MODELS_PATH = 'data/model/lgb_models.pickle'
with open(LGB_MODELS_PATH, 'rb') as models:
    lgb_models = pickle.load(models)
def evaluate_smiles(smiles):
    print(smiles)
    #增加对得分的过滤，不合理返回none
    # score=np.random.randint(0,10,4)
    # print(smiles,':',score)

    score=[predict_EGFR(smiles),predict_Solubility(smiles),predict_Permeability(smiles),
           predict_Meta(smiles),predict_Tox(smiles),calculate_qed_score(smiles),
           calculate_radscore(smiles)]

    return score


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


def calc_affinity(sml,
                  name_protein='8UOB',
                  dir_out='./', prefix='', os_type='linux',
                  dock_type=0, cfg=None):

    file_protein='datasets/{}_chainA_protein.pdb'.format(name_protein)
    file_lig_ref='datasets/{}_chainA_ligand.pdb'.format(name_protein)
    if not os.path.exists(file_lig_ref):
        file_lig_ref = 'datasets/{}_chainA_ligand.sdf'.format(name_protein)

    flexdist='6'
    if cfg is not None:
        # flexdist = str(cfg['flexdist'])
        autobox_add = str(cfg['autobox_add'])
        seed = str(cfg['seed'])
        exhaustiveness = str(cfg['exhaustiveness'])
    else:
        flexdist = '6'
        autobox_add = '1'
        seed = '1000'
        exhaustiveness = '16'

    try:
        mol = Chem.MolFromSmiles(sml)
        m2 = Chem.AddHs(mol)
        status=AllChem.EmbedMolecule(m2)
        if status == -1:
            raise ValueError('RDKIT fail')
        m3 = Chem.RemoveHs(m2)
        file_output = os.path.join(dir_out, prefix + str(time.time()) + '.pdb')
        Chem.MolToPDBFile(m3, file_output)


        smina_cmd_output = os.path.join(dir_out, prefix + str(time.time()))

        if dock_type == 0:
            launch_args = ['/home/th2024/anaconda3/envs/lmlf/bin/smina', '-r', file_protein, '-l', file_output, '--autobox_ligand', file_lig_ref,
                           '--autobox_add', autobox_add, '--seed', seed, '--exhaustiveness', exhaustiveness,
                           '-o', prefix + 'smina_out.mol2', '>>', smina_cmd_output]
        else:
            launch_args = ['/home/th2024/anaconda3/envs/lmlf/bin/smina', '-r', file_protein, '--flexdist_ligand', file_lig_ref, '--flexdist', flexdist,
                           '-l', file_output, '--autobox_ligand', file_lig_ref, '--autobox_add', autobox_add,
                           '--seed', seed, '--exhaustiveness', exhaustiveness,
                           '-o', os.path.join(dir_out,prefix + 'smina_out.mol2'), '>>', smina_cmd_output]

        # launch_args = ['smina', '-r', file_protein, '-l', file_output,
        #                '--autobox_ligand', file_lig_ref, '--autobox_add', '10',
        #                '--seed', '1000', '--exhaustiveness', '9', '-o', prefix+'dockres.pdb']
        launch_string = ' '.join(launch_args)
        logger.info(launch_string)
        p = subprocess.Popen(launch_string, shell=True, stdout=subprocess.PIPE)
        p.communicate()

        affinity = 500
        with open(smina_cmd_output, 'r') as f:
            for lines in f.readlines():
                lines = lines.split()
                if len(lines) == 4 and lines[0] == '1':
                    affinity = float(lines[1])

        if 'win' in os_type:
            prefix_del = 'del '
        else:
            prefix_del = 'rm -rf '
        p = subprocess.Popen(prefix_del + smina_cmd_output, shell=True, stdout=subprocess.PIPE)
        p.communicate()
        p = subprocess.Popen(prefix_del + file_output, shell=True, stdout=subprocess.PIPE)
        p.communicate()
    except Exception as e:
        affinity = 500
        print(e)

    if affinity == 500:
        logger.error('**** Affinity error. ****')

    return -affinity

