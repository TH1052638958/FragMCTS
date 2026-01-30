import pandas as pd
from evaluate_div import calculate_diversity,calculate_valid


#input_file='/home/th2024/mctsllm/GSK3b_dual_target_fragment_2/result_89.0.csv'
#input_file='/home/th2024/mctsllm/GSK3b_7target_fragment_1/result.csv'
#input_file='/home/th2024/result_GSK3b/PMMG/result_C1.0.csv'
#input_file='/home/th2024/result_GSK3b/ReINVENT/score_normal.csv'
input_file='/home/th2024/result_GSK3b/ParetoDrug/score_normal.csv'
#input_file='/home/th2024/result_GSK3b/MARS/score_normal.csv'
#input_file='/home/th2024/result_GSK3b/AIxFuse/score_normal.csv'
#input_file='/home/th2024/CombiMOTS/data/score_EGFR_MET_normal.csv'
#input_file='/home/th2024/result_DHODH/ours_dual_target/result_63.0_all.csv'
a='smile'

df=pd.read_csv(input_file)
unq=df[a].nunique() / len(df)
print(unq)
smiles_list=list(df.iloc[:,0])
# valid=calculate_valid(smiles_list)
# print(valid)
div=calculate_diversity(smiles_list)

print(div)



