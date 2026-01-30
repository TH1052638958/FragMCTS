import os
import subprocess
from loguru import logger
from rdkit import Chem
from rdkit.Chem import AllChem
import time
from easydict import EasyDict
from tqdm import tqdm
import numpy as np
from reward.docking import calc_affinity
import pandas as pd

if __name__=='__main__':
    # CC1=CC=CN=C1N[C@@H]1CCC2CCCCC21N=Cc1ccc2c(c1)CNC2c1nc(N)c2ccccc2n1
    # smiles = 'C[C@H]1CC[C@H](C2=C3C=CC=CC=C3NC=C2)C[C@H]1[C@H]1CN(C2=C3C=CC=CC=C3NC=C2)C[C@@H]1C'
    #smiles_list=['C(=O)C1=C(N2C[C@H](C(=O)O)C3=C(C=CC=C3)C2=O)C2=C(Cl)C=CC=C2C1=O']
    smiles_list = [ 'ClC1=CC(C2=CC=CC3=C2C=CC=C3)=CC=C1NC([C@H]4CC[C@@H]4N)=O']
    #smiles_list=['C1=CC=C(C2=C(C(=O)C3=CC=CC=C3)N(CC4=CC=C(F)C(C)=C4F)C(=O)O2)C=C1']
    #smiles_list=['C1=CC=C2C(=C1)C(=CC=C2C)OC1=CC=C2C(C)=CC=CC2=C1C(F)(F)C']
    # data_df=pd.read_csv('top_8UOB/init.csv')
    # smiles_list=list(data_df.iloc[:,0])
    import ruamel.yaml as yaml
    from easydict import EasyDict
    # with open('config_smina_6IGX_autobox=8.yaml') as f:
    #     cfg_smina = yaml.load(f, Loader=yaml.Loader)
    # cfg_smina = EasyDict(cfg_smina)
    # protein_list=['7RPZ','8AZZ','6MBT','6OIM']
    protein_list = ['6MBT']
    #12d 12v wild 12c
    for k in protein_list:
        for i in range(len(smiles_list)):
            max=0
            max_idx=0
            smiles=smiles_list[i]
            print(f'Docking mol_{i}:{smiles} for {k} ................')
            for j in range(20):
                print(f'iter_{j}')
                score=calc_affinity(smiles, dir_out='smina', name_protein=k,prefix=f'AAmol_{k}_{i}_iter_{j}_',dock_type=0)
                print(score)
                if(score>max):
                    max=score
                    max_idx=j
                print('max score:',max)
                print('max idx:',max_idx)
            print('-------------------------------------------------------')



