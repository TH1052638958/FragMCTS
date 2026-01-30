import os.path

import pandas as pd
import numpy as np
import argparse
parser = argparse.ArgumentParser(
        description="evaluate arg")
parser.add_argument('--filename',type=str,required=True)
parser.add_argument('--outfile-path',type=str,required=True)
parser.add_argument('--protein',type=str,required=True)
args=parser.parse_args()
if args.protein=='EGFR':
    from reward.EGFR_MET_reward import evaluate_smiles
    p1='EGFR'
    p2='MET'
elif args.protein=='GSK3b':
    from reward.GSK3b_JNK3_reward import evaluate_smiles
    p1='GSK3b'
    p2='JNK3'
elif args.protein=='RORgt':
    from reward.RORgt_DHODH_reward import evaluate_smiles
    from reward.RORgt_DHODH_reward import predict_DHODH
    p1='RORgt'
    p2='DHODH'

def save_result(smiles,score_list,out_file_name):
    objective_values_list1 = np.array(score_list)
    df = pd.DataFrame({'smile': smiles, p1: objective_values_list1[:, 0], p2: objective_values_list1[:, 1],
                       'Sol': objective_values_list1[:, 2],
                       'Per': objective_values_list1[:, 3], 'Meta': objective_values_list1[:, 4],
                       'Tox': objective_values_list1[:, 5],
                       'QED': objective_values_list1[:, 6], 'SA': objective_values_list1[:, 7]})
    df.to_csv(out_file_name, index=False)


file_name=args.filename
out_file=args.outfile_path
data_df=pd.read_csv(file_name)
smiles=list(data_df.iloc[:,0])
j1=list(data_df.iloc[:,1])
j1=list(data_df.iloc[:,2])
j3=list(data_df.iloc[:,3])
j4=list(data_df.iloc[:,4])
j5=list(data_df.iloc[:,5])
j6=list(data_df.iloc[:,6])
j7=list(data_df.iloc[:,7])
j8=list(data_df.iloc[:,8])
smiles_list=[]
score_list=[]
for i in range(len(smiles)):
    score1=predict_DHODH(smiles[i])
    smiles_list.append(smiles[i])
    score=[j1[i],score1,j3[i],j4[i],j5[i],j6[i],j7[i],j8[i]]
    score_list.append(score)
    if i%100==0:
        out_file_name=os.path.join(out_file,'new_'+str(i/100)+'.csv')
        save_result(smiles_list,score_list,out_file_name)
out_file_name=os.path.join(out_file,'result_new.csv')
save_result(smiles_list,score_list,out_file_name)
