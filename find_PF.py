import pandas as pd
from chemtsv2.utils import dominated
import numpy as np



# file_name='/home/th2024/result_DHODH/AIxFuse/score_normal_new.csv'
# out='/home/th2024/result_DHODH/AIxFuse/pf.csv'
file_name='/home/th2024/result_DHODH/CombiMOTS/result.csv'
out='/home/th2024/result_DHODH/CombiMOTS/pf.csv'
# file_name='/home/th2024/result_DHODH/AIxFuse/score_normal_new.csv'
# out='/home/th2024/result_DHODH/AIxFuse/pf.csv'
df=pd.read_csv(file_name)
smiles=list(df.iloc[:,0])
if len(df.iloc[1,:])==9:
    p1 = list(df.iloc[:, 1])
    p2 = list(df.iloc[:, 2])
    p3 = list(df.iloc[:, 4])
    p4 = list(df.iloc[:, 5])
    p5 = list(df.iloc[:, 6])
    p6 = list(df.iloc[:, 7])
    p7 = list(df.iloc[:, 8])
else:
    p1=list(df.iloc[:,1])
    p2 = list(df.iloc[:, 2])
    p3 = list(df.iloc[:, 3])
    p4 = list(df.iloc[:, 4])
    p5 = list(df.iloc[:, 5])
    p6 = list(df.iloc[:, 6])
    p7 = list(df.iloc[:, 7])
pf=[np.array([None]*7)]*len(smiles)
for i in range(len(smiles)):
    score=np.array([p1[i],p2[i],p3[i],p4[i],p5[i],p6[i],p7[i]])
    domated_fag=False
    for j in range(i):
        score1=pf[j]

        if score1[0]==None:
            continue
        else:

            if dominated(score1,score):
                domated_fag=True
                break
            else:
                if dominated(score,score1):
                    pf[j]=np.array([None]*7)



    if not domated_fag:
        pf[i]=score
pf_label=[]
for i in pf:
    if i[0] ==None:
        pf_label.append(0)
    else:
        pf_label.append(1)

fag=pf_label
result=[]
num=0
for i in fag:
    num+=i
    result.append(num)
df['IS_PARETO_FRONT']=pf_label
df['TOTAL_PF']=result
df.to_csv(out,index=False)

