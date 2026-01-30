# # import numpy as np
# # score_list=[1,2,3,5,6,9,7,4]
# # m = np.amax(score_list)
# # print(m)
# # indices = np.nonzero(score_list == m)
# # print(indices)
# # print(indices[0])
# # from numpy.random import default_rng
# # con=default_rng()
# # k=con.choice(indices[0])
# # print(k)
# # a="a"
# # b="a"
# # print(a==b)
#
# from chemtsv2.mcts import Node, State
# import numpy as np
#
# S_Root=State(fragment_list=["1"])
# Root=Node(S_Root)
# S_Child1=State(fragment_list=["1","a"],parent=Root)
# Child1=Node(S_Child1)
# S_Child2=State(fragment_list=["1","b"],parent=Root)
# Child2=Node(S_Child2)
# Root.state.child_nodes.append(Child1)
# Root.state.child_nodes.append(Child2)
# print(Root.state.visits)
# print(Root.state.total_reward)
# r=np.array([1,2,3,5])
# Child1.update(r)
# r1=np.array([1,2,3,4])
# Child2.update(r1)
# Root.update(r)
# Root.update(r1)
# a=Root.select_node()
#
# print(a.state.visits)
# print(a.state.total_reward)
# c=Root.expend(["2","3"])
# print(Root.state.visits)
# print(Root.state.total_reward)
# for i in Root.state.child_nodes:
#     print(i.state.fragment_list)
# print("------------")
# S=State(fragment_list=["a"],n_obj=4)
# ST=S.clone(include_visit=True,include_parent_node=True,include_child_node=True,include_total_reward=True)
# ST.add_fragment("123")
# print(ST.fragment_list)
# print(S.fragment_list)
#
#
# fragment_lib=["a","b"]
# s=",".join(fragment_lib)
# print(s)
# prompt = "Generate a novel valid drug-like molecule SMILES which contains one fragment of [{}] at least and do not generate any English text.".format(s)
# print(prompt)
# from reward.My_reward import evaluate_smiles
#
# score1=evaluate_smiles("1")
# score2=evaluate_smiles("2")
# score3=np.mean([score1,score2],axis=0)
# print(score1)
# print(score2)
# print(score3)
#
# import copy
# import random
# a=['1','1','2','3','2']
# b=copy.deepcopy(a)
# random.shuffle(b)
# print(a)
# print(b)
#
# from chemtsv2.mcts import Node, State
# s=State()
# s.fragment_list.append('1')
# a=s.clone()
# a.fragment_list.append('2')
# print(s.fragment_list)
# print(a.fragment_list)
#

# a=dict()
# a['1']=[1,2,3]
# print(a)
# a['2']=[1,1,1]
#
# print(a)
# b=dict()
# b['3']=[1,2,3]
# c=a|b
# print(c)
# print('1' in c.keys())
# print(list(c.keys()))

# import numpy as np
# # from chemtsv2.utils import dominated
# # print(dominated(np.array([9,3,8,4]),np.array([1,2,3,4])))
#
# from chemtsv2.mcts import MCTS
# M=MCTS(None,None,None,None,{'0':np.array([1,2,3,4])})
# mol1=['1','2','3','4']
# M.update_fragment_library(mol1)
# print(M.fragment_library)
# mol2=['1','5','0']
# M.update_fragment_library(mol2)
# print(M.fragment_library)

# from reward.My_reward import calculate_radscore
# s='CCC'
# sa=calculate_radscore(s)
# print(sa)
# import pickle
# from rdkit.Chem import AllChem
# LGB_MODELS_PATH = 'data/model/lgb_models.pickle'
# with open(LGB_MODELS_PATH, 'rb') as models:
#     lgb_models = pickle.load(models)
# mol=AllChem.MolFromSmiles('NC[C@@H](NC(=O)N1CCCC[C@@H]1c1ncc[nH]1)C1CC1')
# a=AllChem.GetMorganFingerprintAsBitVect(mol, 2, 2048)
# fp = [a]
# print(fp)
# raw = lgb_models['EGFR'].predict(fp)[0]
# print(raw)
# import pandas as pd
# init_smiles_df=pd.read_csv('init.csv')
# init_smiles=init_smiles_df.iloc[:,0]
# print(init_smiles)
# import yaml
# with open('config/my.yaml', "r") as f:
#     conf = yaml.load(f, Loader=yaml.SafeLoader)
# print(conf['basic']['threshold']['generation_num'])
# print(conf[])
# from chemtsv2.utils import extract_fragment_by_BRICS
# a='C1CC2(CN(C)C)CC3CC(C2)CC1C3'
# b=extract_fragment_by_BRICS(a,True)
# print(b)
# from reward.My_reward import evaluate_smiles
# a='C[C@H](N)CCCC(F)(F)Fc1ccc(C(=O)Nc2ccccc2)cc1'
# b=evaluate_smiles(a)
# print(b)
# from rdkit import Chem
# a='C1=CC=C(C2=CC=CC=C2C[C@]23CN(C)CC[C@@]3(C1)O2)C=C1'
# molecule = Chem.MolFromSmiles(a)
# print(molecule)

# a=2*(2-1)/2
# print(a)
# print(int(a))
# a=[]
# a.append([1,2,3])
# a.append([4,5,6])
# print(a[:,0])
# a={'1':1,'2':2}
# b=a.pop('3',None)
# print(a)
# print(b)
# from chemtsv2.mcts import Node,State,MCTS
# from chemtsv2.utils import back_propagation
# state = State()
# node1=Node(state=state,conf=None)
# state_new=node1.state.clone()
# node2=node1.add_node('1',state_new)
# state_new=node2.state.clone()
# node3=node2.add_node('2',state_new)
# print(node1==node2)
# print(node3==node2)
# print(node3==node1)
# back_propagation(node3,5)
# print(node1==node2)
# print(node3==node2)
# print(node3==node1)
# a=dict()
# a['1']=5
# print('1' in a)
# a=[[1,2,3],[4,5,6]]
# b=['1','2']
# import pandas as pd
# data=pd.DataFrame({'b':b,'a':a})
# data.to_csv('test.csv',index=False)
# data1=pd.read_csv('test.csv')
# m=list(data1.iloc[:,1])
# print(m)
# a={'1':1,'2':2,'3':3,'4':4}
# import random
# keys=a.keys()
# new_keys=random.sample(keys,2)
# b=dict()
# for k in new_keys:
#     b[k]=a[k]
# print(b)
# import numpy as np
# fragment_score_np=np.array([1,2,3,4,5,6,7,9,8])
# weight=fragment_score_np/sum(fragment_score_np)
# m=['12','1','2','3','5','6','7','8','9']
# a=np.random.choice(m,size=3,replace=False,p=weight)
# print(a)
# fp_gen=[1,2,3,4,5,6,7,8,9,10]
# for i in range(len(fp_gen)):
#     fp1 = fp_gen[i]
#     for fp2 in fp_gen[i+1:]:
#         print(fp1,fp2)


'''
#ParetoDrug result process
import json
import pandas as pd
with open ('/home/th2024/ParetoDrug/experiment/LT/gpu_freq_mcts_150_2025_12_01_15_13_20_30.pt_My/res.json') as fp:
    json_data = json.load(fp)
    print('这是读取到文件数据的数据类型：', type(json_data))
    keys=json_data.keys()
    print(keys)
    num=0
    smiles=[]
    allsmiles=json_data['allSmiles']
    for i in allsmiles:
        for j in i:
            num=num+1
            smiles.append(j)
    print(num)
    df=pd.DataFrame({'smiles':smiles}).to_csv('/home/th2024/ParetoDrug/experiment/LT/gpu_freq_mcts_150_2025_12_01_15_13_20_30.pt_My/result.csv',index=False)
'''
import os.path

import numpy as np

# import pandas as pd
# from chemtsv2.utils import max_gauss
# file='/home/th2024/result_DHODH/AIxFuse/AIxFuse_reward.csv'
# data=pd.read_csv(file)
# smiles=list(data.iloc[:,0])
# s1=list(data.iloc[:,1])
# s2=list(data.iloc[:,2])
# s3=list(data.iloc[:,3])
# s4=list(data.iloc[:,4])
# s5=list(data.iloc[:,5])
# s6=list(data.iloc[:,6])
# s7=list(data.iloc[:,7])
# s8=list(data.iloc[:,8])
# for i in range(len(smiles)):
#     s1[i]=max_gauss(s1[i],a=1,mu=15,sigma=3)
#     s2[i] = max_gauss(s2[i], a=1, mu=15, sigma=3)
# df = pd.DataFrame({'smile': smiles, 'GSK3b': s1,'JNK3':s2,
#                    'Sol': s3,
#                    'Per': s4, 'Meta': s5,
#                    'Tox': s6,
#                    'QED': s7, 'SA': s8})
# out_file='/home/th2024/result_DHODH/AIxFuse/score_normal_new.csv'
# df.to_csv(out_file,index=False)



# import pandas as pd
# from chemtsv2.utils import max_gauss
# file='/home/th2024/result_DHODH/PMMG/result_C1.0.csv'
# data=pd.read_csv(file)
# smiles=list(data.iloc[0:10000,0])
# s1=list(data.iloc[0:10000,1])
# s2=list(data.iloc[0:10000,2])
# s3=list(data.iloc[0:10000,3])
# s4=list(data.iloc[0:10000,4])
# s5=list(data.iloc[0:10000,5])
# s6=list(data.iloc[0:10000,6])
# s7=list(data.iloc[0:10000,7])
# s8=list(data.iloc[0:10000,8])
#
# df = pd.DataFrame({'smile': smiles, 'GSK3b': s1,'JNK3':s2,
#                    'Sol': s3,
#                    'Per': s4, 'Meta': s5,
#                    'Tox': s6,
#                    'QED': s7, 'SA': s8})
# out_file='/home/th2024/result_DHODH/PMMG/result_10000.csv'
# df.to_csv(out_file,index=False)


# import random
# fragment_random=['1','2','3','4']
# random.shuffle(fragment_random)
# fragment_prompt=",".join(fragment_random)
# print(fragment_random)

# import importlib
#
# a=importlib.import_module('reward.GSK3b_JNK3_two_target')
# evaluate_smiles=a.evaluate_smiles

# result=dict()
# result['smiles']=1
# for i in range(8):
#     result[str(i)]=1
# print(result)


# from rdkit import Chem
# from rdkit.Chem import Descriptors
#
#
# smiles = "c1ccccc1C(=O)O" # 苯甲酸
# mol = Chem.MolFromSmiles(smiles)
# logp_value = Descriptors.MolLogP(mol)
# print("MolLogP:", logp_value)




#evaluate others begin

# from reward.Other_reward import evaluate_smiles
# import pandas as pd
#
#
# filename='/home/th2024/mctsllm/GSK3b_dual_target_fragment_2/result_103.0.csv'
# data=pd.read_csv(filename)
# smiles=list(data.iloc[:,0])
# score1=list(data.iloc[:,1])
# score2=list(data.iloc[:,2])
# score3=[]
# score4=[]
# score5=[]
# score6=[]
# score7=[]
# score8=[]
# for s in smiles:
#     reward=evaluate_smiles(s)
#     score3.append(reward[0])
#     score4.append(reward[1])
#     score5.append(reward[2])
#     score6.append(reward[3])
#     score7.append(reward[4])
#     score8.append(reward[5])
# outfile='/home/th2024/mctsllm/GSK3b_dual_target_fragment_2/result_103.0_all.csv'
# pd.DataFrame({'smiles':smiles,'score1':score1,'score2':score2,'score4':score4,'score5':score5,
#               'score6':score6,'score7':score7,'score8':score8}).to_csv(outfile,index=False)


#evaluate others end

# from chemtsv2.utils import max_gauss
#
# a=max_gauss(11,1,15,5)
# print(a)

# from rdkit import Chem
#
#
#
# smiles = "C[C@H]1O[C@H]1P(=O)(O)O.NC(CO)(CO)CO" # 苯甲酸
# a=smiles.split('.'
#                )
# print(a)
# mol = Chem.MolFromSmiles(smiles)
#
# frags=Chem.GetMolFrags(mol)
# print(frags)
# print(len(frags))



# from reward.Other_reward import evaluate_smiles
# import pandas as pd
#
#
# filename='/home/th2024/LLM/GPT.csv'
# data=pd.read_csv(filename)
# smiles=list(data.iloc[:,0])
#
# score3=[]
# score4=[]
# score5=[]
# score6=[]
# score7=[]
# score8=[]
# for s in smiles:
#     reward=evaluate_smiles(s)
#     score3.append(reward[0])
#     score4.append(reward[1])
#     score5.append(reward[2])
#     score6.append(reward[3])
#     score7.append(reward[4])
#     score8.append(reward[5])
# outfile='/home/th2024/LLM/GPT_reward.csv'
# pd.DataFrame({'smiles':smiles,'score4':score4,'score5':score5,
#               'score6':score6,'score7':score7,'score8':score8}).to_csv(outfile,index=False)


# dir_file='/home/th2024/C4L/4_2/'
# file_name=os.path.join(dir_file,'result_new.csv')
# file_out=os.path.join(dir_file,'result_final.csv')
# import pandas as pd
# df=pd.read_csv(file_name)
# smiles=list(df.iloc[:,0])
# name=list(df.iloc[:,1])
# cas=list(df.iloc[:,2])
# url=list(df.iloc[:,3])
# score_rear=list(df.iloc[:,4])
# score_new=list(df.iloc[:,5])
# score_final=[]
# for i in range(len(smiles)):
#     score=None
#     s=smiles[i]
#     a=s.split('.')
#     if len(a)>1:
#         score=score_new[i]
#     else:
#         score=score_rear[i]
#
#     score_final.append(score)
# df=pd.DataFrame({'smiles':smiles,'name':name,'cas':cas,'url':url,'score':score_final})
# df.to_csv(file_out,index=False)




#
# dir_file='/home/th2024/C4L'
#
# path_list=['0_1','0_2','0_3','0_4','1_1','2_1','4_1','4_2']
#
# import pandas as pd
# result_dict=dict()
# c_list=[]
# for p in path_list:
#     d=os.path.join(dir_file,p)
#     file_name = os.path.join(d, 'result_final.csv')
#     df = pd.read_csv(file_name)
#
#     smiles=list(df.iloc[:,0])
#     name=list(df.iloc[:,1])
#     cas=list(df.iloc[:,2])
#     url=list(df.iloc[:,3])
#     score=list(df.iloc[:,4])
#     if p=='0_1':
#         result_dict['smiles']=smiles
#         result_dict['name']=name
#         result_dict['cas']=cas
#         result_dict['url']=url
#     score=np.array(score)
#     result_dict[p]=-1*score
#     c = np.argsort(result_dict[p])
#     c=list(c)
#     c_list.append(c)
# thread=200
# result=[0]*len(result_dict['smiles'])
#
# for i in c_list:
#     for j in range(len(i)):
#         sorte=i[j]
#         if sorte <thread:
#
#             result[j]=result[j]+1
#
# num=0
# filted_smiles=[]
# filted_name=[]
# filted_cas=[]
# filted_url=[]
# p_1=[]
# p_2=[]
# p_3=[]
# p_4=[]
# p_5=[]
# p_6=[]
# p_7=[]
# p_8=[]
# for i in range(len(result)):
#     a=result[i]
#     if a >=3:
#         num+=1
#         filted_smiles.append(result_dict['smiles'][i])
#         filted_name.append(result_dict['name'][i])
#         filted_cas.append(result_dict['cas'][i])
#         filted_url.append(result_dict['url'][i])
#         p_1.append(result_dict['0_1'][i])
#         p_2.append(result_dict['0_2'][i])
#         p_3.append(result_dict['0_3'][i])
#         p_4.append(result_dict['0_4'][i])
#         p_5.append(result_dict['1_1'][i])
#         p_6.append(result_dict['2_1'][i])
#         p_7.append(result_dict['4_1'][i])
#         p_8.append(result_dict['4_2'][i])
#
# print(num)
#
#
#
#
# df=pd.DataFrame(result_dict)
# file_out='/home/th2024/C4L/result_all.csv'
# df.to_csv(file_out,index=False)
#
#
# pd.DataFrame({'smiles':filted_smiles,'name':filted_name,'cas':filted_cas,'url':filted_url,
#               '0_1':p_1,'0_2':p_2,'0_3':p_3,'0_4':p_4,
#               '1_1':p_5,'2_1':p_6,'4_1':p_7,'4_2':p_8}).to_csv('/home/th2024/C4L/result_filted.csv',index=False)
#


#
#
# from evaluate_div import calculate_diversity
# a=['C1(N)CCC1C(=O)NC2=CC=C(C3=CC=CC4=C3C=CC=C4)C=C2Cl','C1(N)CCC1C(=O)NC2=CC=C(C3=CC=CC4=C3C=CC=C4)C=C2Cl']
# print(calculate_diversity(a))

# from rdkit import Chem
# import pandas as pd
# from tqdm import *
#
# data=pd.read_csv('/home/th2024/mol_opt/data/zinc.csv')
# smiles=data.iloc[:,0]
# sunstructure='C1=CC=C(F)C(C)=C1F'
# patt=Chem.RemoveHs(Chem.MolFromSmiles(sunstructure))
# patt=Chem.SanitizeMol(patt)
# result=[]
# for j in tqdm(smiles):
#     i=j
#     if len(result)>1000:
#         break
#     if len(i)>500:
#         continue
#     try:
#         mol=Chem.MolFromSmiles(i)
#         mol=Chem.RemoveHs(mol)
#         mol=Chem.SanitizeMol(mol)
#         tag=mol.HasSubstructMatch(patt)
#     except:
#         continue
#
#     if tag :
#         result.append(i)
# pd.DataFrame({'smiles':result}).to_csv('/home/th2024/LLM/zinc_sub.csv',index=False)
# import numpy as np
# import os
# import subprocess
# from loguru import logger
# from rdkit import Chem
# from rdkit.Chem import AllChem
# import time
# from rdkit.Chem import Descriptors, QED
# import os
# import sys
# from chemtsv2.utils import max_gauss, min_gauss
# from rdkit.Chem import RDConfig
# sys.path.append(os.path.join(RDConfig.RDContribDir, 'SA_Score'))
# import sascorer
# import pickle
# from reward.docking import calc_affinity
# smiles='ClC1=CC(C2=CC=CC3=C2C=CC=C3)=CC=C1NC([C@H]4CC[C@@H]4N)=O'
# m=Chem.MolFromSmiles(smiles)
# sa_score = sascorer.calculateScore(m)
# qed_score = QED.qed(m)
# print(qed_score,sa_score)

from chemtsv2.utils import max_gauss
a=max_gauss(11,1,15,3)
print(a)




