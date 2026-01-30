from rdkit import Chem,DataStructs
from rdkit.Chem import AllChem

def calculate_valid(smiles_list):
    sl = []
    for s in smiles_list:
        if len(s) > 500:
            continue
        else:
            sl.append(s)
    num=len(sl)
    valid=0
    while s in sl:
        if Chem.MolFromSmiles(s):
            valid=valid+1
    return valid/num
def calculate_diversity(smiles_list):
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
    mols = [Chem.MolFromSmiles(s) for s in sl]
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

    # Calculate sum of pairwise similarities
    similarity = 0
    for i in range(len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        similarity += sum(sims)

    n = len(fps)
    n_pairs = n * (n - 1) / 2
    diversity = 1 - similarity / n_pairs

    return valid, diversity