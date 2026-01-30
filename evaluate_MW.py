import pandas as pd




#input_file='/home/th2024/mctsllm/GSK3b_dual_target_fragment_2/result_103.0.csv'
#input_file='/home/th2024/mctsllm/GSK3b_7target_fragment_1/result.csv'
#input_file='/home/th2024/result_GSK3b/PMMG/result_C1.0.csv'
#input_file='/home/th2024/result_GSK3b/ReINVENT/score_normal.csv'
#input_file='/home/th2024/result_GSK3b/ParetoDrug/score_normal.csv'
#input_file='/home/th2024/result_GSK3b/MARS/score_normal.csv'
#input_file='/home/th2024/result_GSK3b/AIxFuse/score_normal.csv'

# file_list=['/home/th2024/result_DHODH_1/ours/pf.csv','/home/th2024/result_DHODH/CombiMCTS/pf.csv','/home/th2024/result_DHODH/AIxFuse/pf.csv',
#            '/home/th2024/result_DHODH/JTVAE/pf.csv','/home/th2024/result_DHODH/MARS/pf.csv','/home/th2024/result_DHODH/ParetoDrug/pf.csv',
#            '/home/th2024/result_DHODH/ReINVENT/pf.csv','/home/th2024/result_DHODH/PMMG/pf.csv']
# file_list=['/home/th2024/result_DHODH/ours_7_target/pf.csv','/home/th2024/result_DHODH/CombiMCTS/pf.csv','/home/th2024/result_DHODH/AIxFuse/pf.csv',
#            '/home/th2024/result_DHODH/JTVAE/pf.csv','/home/th2024/result_DHODH/MARS/pf.csv','/home/th2024/result_DHODH/ParetoDrug/pf.csv',
#            '/home/th2024/result_DHODH/ReINVENT/pf.csv','/home/th2024/result_DHODH/PMMG/pf.csv']
# file_list=['/home/th2024/mctsllm/GSK3b_7target_fragment_1/pf.csv','/home/th2024/result_GSK3b/CombiMCTS/pf.csv','/home/th2024/result_GSK3b/AIxFuse/pf.csv',
#            '/home/th2024/result_GSK3b/JTVAE/pf.csv','/home/th2024/result_GSK3b/MARS/pf.csv','/home/th2024/result_GSK3b/ParetoDrug/pf.csv',
#            '/home/th2024/result_GSK3b/ReINVENT/pf.csv','/home/th2024/result_GSK3b/PMMG/pf.csv']
file_list=['/home/th2024/mctsllm/GSK3b_dual_target_fragment_2/pf.csv','/home/th2024/result_GSK3b/CombiMCTS/pf.csv','/home/th2024/result_GSK3b/AIxFuse/pf.csv',
           '/home/th2024/result_GSK3b/JTVAE/pf.csv','/home/th2024/result_GSK3b/MARS/pf.csv','/home/th2024/result_GSK3b/ParetoDrug/pf.csv',
           '/home/th2024/result_GSK3b/ReINVENT/pf.csv','/home/th2024/result_GSK3b/PMMG/pf.csv']


#div
# from evaluate_div import calculate_diversity
# for input_file in file_list:
#     df = pd.read_csv(input_file)
#
#     smiles=list(df.iloc[:,0])
#     div=calculate_diversity(smiles)
#
#
#     print(div[1])

#SR
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors
a=[]
for input_file in file_list:
    df = pd.read_csv(input_file)
    smiles=df.iloc[:,0]
    result=[]
    for s in smiles:
        if len(s)>400:
            continue

        # 创建分子对象
        try:
            mol = Chem.MolFromSmiles(s)

            # 计算分子量
            mol_weight = Descriptors.MolWt(mol)
            result.append(mol_weight)
        except:
            continue
    a.append(sum(result)/len(result))
print(a)



