import pandas as pd
from chemtsv2.utils import dominated
import numpy as np


file_list=['/home/th2024/result_DHODH/ours_7_target/result.csv','/home/th2024/result_DHODH/CombiMCTS/score_normal_new.csv','/home/th2024/result_DHODH/AIxFuse/score_normal_new.csv',
           '/home/th2024/result_DHODH/JTVAE/100.0.csv','/home/th2024/result_DHODH/MARS/score_normal_new.csv','/home/th2024/result_DHODH/ParetoDrug/score_normal_new.csv',
           '/home/th2024/result_DHODH/ReINVENT/score_normal_new.csv','/home/th2024/result_DHODH/PMMG/result_10000.csv']
out='/home/th2024/result_DHODH/pf_all.csv'
# file_name='/home/th2024/result_DHODH/AIxFuse/score_normal_new.csv'
# out='/home/th2024/result_DHODH/AIxFuse/pf.csv'
p1=[]
p2=[]
p3=[]
p4=[]
p5=[]
p6=[]
p7=[]
smiles=[]
for file_name in file_list:


# file_name='/home/th2024/result_DHODH/AIxFuse/score_normal_new.csv'
# out='/home/th2024/result_DHODH/AIxFuse/pf.csv'
    df=pd.read_csv(file_name)
    smiles_tem =list(df.iloc[:,0])
    if len(df.iloc[1,:])==9:
        p1_tem = list(df.iloc[:, 1])
        p2_tem  = list(df.iloc[:, 2])
        p3_tem  = list(df.iloc[:, 4])
        p4_tem  = list(df.iloc[:, 5])
        p5_tem  = list(df.iloc[:, 6])
        p6_tem  = list(df.iloc[:, 7])
        p7_tem  = list(df.iloc[:, 8])
    else:
        p1_tem =list(df.iloc[:,1])
        p2_tem  = list(df.iloc[:, 2])
        p3_tem  = list(df.iloc[:, 3])
        p4_tem  = list(df.iloc[:, 4])
        p5_tem  = list(df.iloc[:, 5])
        p6_tem  = list(df.iloc[:, 6])
        p7_tem  = list(df.iloc[:, 7])
    p1+=p1_tem
    p2+=p2_tem
    p3+=p3_tem
    p4+=p4_tem
    p5+=p5_tem
    p6+=p6_tem
    p7+=p7_tem
    smiles+=smiles_tem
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
a=dict()
a['SMILES']=smiles
a['IS_PARETO_FRONT']=pf_label
a['TOTAL_PF']=result
df=pd.DataFrame(a)

df.to_csv(out,index=False)

