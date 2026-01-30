import pandas as pd
from rdkit import Chem,DataStructs
from rdkit.Chem import AllChem
from rdkit.Chem.Scaffolds import MurckoScaffold
# def calculate_diversity(smiles_init,smiles_list):
#     """
#     Calculate diversity of molecules using pairwise Tanimoto distance over Morgan fingerprints.
#     Diversity = 1 - 2/(n(n-1)) * sum(sim(X,Y))
#
#     Args:
#         df: DataFrame containing SMILES
#         smiles_col: Name of SMILES column
#     Returns:
#         float: Diversity score
#     """
#     # Convert SMILES to molecules and get fingerprints
#     sl=[]
#     for s in smiles_list:
#         if len(s)>500:
#             continue
#         else:
#             sl.append(s)
#     mols = [Chem.MolFromSmiles(s) for s in sl]
#     mols_init=[Chem.MolFromSmiles(s) for s in smiles_init]
#     total=len(mols)
#     invalid=0
#     for a in mols:
#         if a==None:
#             invalid=invalid+1
#     valid=1-invalid/total
#     mols = [m for m in mols if m is not None]  # Remove invalid molecules
#
#     if len(mols) < 2:  # Need at least 2 molecules for diversity
#         return 0.0
#     q=[MurckoScaffold.GetScaffoldForMol(m) for m in mols]
#     w=[MurckoScaffold.GetScaffoldForMol(m) for m in mols_init]
#     fps = [AllChem.GetMorganFingerprintAsBitVect(m, 3, 2048) for m in q]
#     fpd_init=[AllChem.GetMorganFingerprintAsBitVect(m, 3, 2048) for m in w]
#     # Calculate sum of pairwise similarities
#     similarity = 0
#     m=0
#     for i in range(len(fps)):
#         sims = DataStructs.BulkTanimotoSimilarity(fps[i], fpd_init)
#
#         max_sim=max(sims)
#         m+=max_sim
#         sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i:])
#         similarity += sum(sims)
#
#     n = len(fps)
#     div_max=1-m/n
#     n_pairs = n*len(fpd_init)
#     diversity = 1 - similarity / n_pairs
#
#     return div_max, diversity
#
#
# # file_name='/home/th2024/result_DHODH/ours_7_target/result_94.0.csv'
# # out='/home/th2024/result_DHODH/ours_7_target/exploration_init.csv'
# # file_name='/home/th2024/result_DHODH/CombiMCTS/score_normal_new.csv'
# # out='/home/th2024/result_DHODH/CombiMCTS/exploration_init.csv'
# # file_name='/home/th2024/result_DHODH/AIxFuse/score_normal_new.csv'
# # out='/home/th2024/result_DHODH/AIxFuse/exploration_init.csv'
#
# # file_name='/home/th2024/mctsllm/GSK3b_7target_fragment_1/result.csv'
# # out='/home/th2024/result_GSK3b/ours/exploration_init.csv'
# # file_name='/home/th2024/CombiMOTS/result/GSK.csv'
# # out='/home/th2024/result_GSK3b/CombiMCTS/exploration_init.csv'
# # file_name='/home/th2024/result_GSK3b/AIxFuse/score_normal_new.csv'
# # out='/home/th2024/result_GSK3b/AIxFuse/exploration_init.csv'
# df=pd.read_csv(file_name)
# begin=[100*i for i in range(100)]
# smiles_init=df.iloc[0:2000,0]
# result=[]
# for i in range(len(begin)):
#     print(i)
#     a=begin[i]
#     try:
#         b = begin[i + 1]
#
#     except:
#         b = len(df) - 1
#     smiles=df.iloc[a:b,0]
#     try:
#         div=calculate_diversity(smiles_init,smiles)
#     except:
#         div=[0,0]
#     div=div[0]
#     result.append(div)
# pd.DataFrame({'div':result}).to_csv(out,index=False)
# #



import pandas as pd
from rdkit import Chem,DataStructs
from rdkit.Chem import AllChem
def calculate_sim_with_init(smiles_init,smiles_list):
    """
    Calculate diversity of molecules using pairwise Tanimoto distance over Morgan fingerprints.
    Diversity = 1 - 2/(n(n-1)) * sum(sim(X,Y))

    Args:
        df: DataFrame containing SMILES
        smiles_col: Name of SMILES column
    Returns:
        float: Diversity score
    """
    # Convert SMILES to molecules and get fingerprints
    sl=[]
    for s in smiles_list:
        if len(s)>500:
            continue
        else:
            sl.append(s)
    l=[]
    for s in smiles_init:
        if len(s)>500:
            continue
        else:
            l.append(s)
    smiles_init=l
    mols = [Chem.MolFromSmiles(s) for s in sl]
    mols_init=[Chem.MolFromSmiles(s) for s in smiles_init]
    total=len(mols)
    invalid=0
    for a in mols:
        if a==None:
            invalid=invalid+1
    valid=1-invalid/total
    mols = [m for m in mols if m is not None]  # Remove invalid molecules

    if len(mols) < 2:  # Need at least 2 molecules for diversity
        return 0.0

    fps = [AllChem.GetMorganFingerprintAsBitVect(m, 3, 2048) for m in mols]
    fpd_init=[AllChem.GetMorganFingerprintAsBitVect(m, 3, 2048) for m in mols_init]
    # Calculate sum of pairwise similarities
    similarity = 0
    m=0
    m_s=[]
    a_s=[]
    for i in range(len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fpd_init)

        max_sim=max(sims)
        m+=max_sim
        # sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i:])
        similarity += sum(sims)
        ave_sim=sum(sims)/len(sims)
        m_s.append(max_sim)
        a_s.append(ave_sim)

    n = len(fps)
    div_max=1-m/n
    n_pairs = n*len(fpd_init)
    diversity = 1 - similarity / n_pairs

    return m_s, a_s


file_name='/home/th2024/mctsllm/GSK3b_7target_fragment_1/result.csv'
init_file=['/home/th2024/mctsllm/init.csv']
out='/home/th2024/mctsllm/GSK3b_7target_fragment_1/init_sim.csv'
# file_name='/home/th2024/result_GSK3b/AIxFuse/score_normal.csv'
# init_file=['/home/th2024/AIxFuse/data/inputs/active_ligands/jnk3/jnk3.csv','/home/th2024/AIxFuse/data/inputs/active_ligands/gsk3b/gsk3b.csv']
# out='/home/th2024/result_GSK3b/AIxFuse/init_sim.csv'
# file_name='/home/th2024/CombiMOTS/result/GSK.csv'
# init_file=['/home/th2024/CombiMOTS/models/gsk3b_jnk3/final_blocks.csv']
# out='/home/th2024/result_GSK3b/CombiMCTS/GSK_init_sim.csv'

# file_name='/home/th2024/result_DHODH/ours_7_target/result_94.0.csv'
# init_file=['/home/th2024/mctsllm/init.csv']
# out='/home/th2024/result_DHODH/ours_7_target/init_sim.csv'
# file_name='/home/th2024/result_DHODH/AIxFuse/score_normal_new.csv'
# init_file=['/home/th2024/AIxFuse/data/inputs/active_ligands/dhodh/dhodh.csv','/home/th2024/AIxFuse/data/inputs/active_ligands/rorgt/rorgt.csv']
# out='/home/th2024/result_DHODH/AIxFuse/init_sim.csv'
# file_name='/home/th2024/CombiMOTS/result/DHODH.csv'
# init_file=['/home/th2024/CombiMOTS/models/dhodh_rorgt/final_blocks.csv']
# out='/home/th2024/result_DHODH/CombiMCTS/DHODH_init_sim.csv'
df=pd.read_csv(file_name)
smiles_result=df.iloc[:,0]
smiles_init=[]
for i in init_file:
    smiles_init+=list(pd.read_csv(i).iloc[:,0])
result=[]
end=0

smiles=smiles_result

div=calculate_sim_with_init(smiles_init,smiles)



pd.DataFrame({'exp_max':div[0],'exp_avg':div[1]}).to_csv(out,index=False)







