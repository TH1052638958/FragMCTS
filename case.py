import os.path

import pandas as pd
from reward.My_reward import evaluate_smiles
from chemtsv2.utils import dominated
import numpy as np
import random
def save_dict(d,file):
    keys = list(d.keys())
    values=list(d.values())
    pd.DataFrame({'smiles':keys,'scores':values}).to_csv(file,index=False)

input_file='/home/th2024/case/Ampc_20k.csv'
out_dir='/home/th2024/case/'
data=pd.read_csv(input_file)
smiles=list(data.iloc[:,0])
smiles=random.sample(smiles,10000)
print(smiles[0])
best_d = dict()
late_d=dict()
for i in range(len(smiles)):
    n=smiles[i]



    score = evaluate_smiles(n)

    best_d[n] = score
first_run = True
last_len = len(best_d)
# 删除子节点中的被支配节点
while len(best_d) != last_len or first_run:
    first_run = False
    last_len = len(best_d)
    keys = list(best_d.keys())
    keys_to_delete = []
    for i in range(len(keys)):
        node1 = keys[i]
        score1 = np.array(best_d[node1])
        for j in range(len(keys)):
            node2 = keys[j]
            score2 = np.array(best_d[node2])
            if dominated(score1, score2):
                keys_to_delete.append(node1)
    for k in keys_to_delete:
        a=best_d.pop(k, None)
        if a !=None:
            late_d[k]=a
save_dict(best_d,os.path.join(out_dir,'fronter.csv'))
save_dict(late_d,os.path.join(out_dir,'dominted.csv'))













