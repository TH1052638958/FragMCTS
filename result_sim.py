from tools import get_fingerpoint
# method=['MACCS','Topological','Morgan','Avalon']
method='Morgan'


def sim_tonimoto(fp_1,fp_2):
    common = 0
    num1=0
    num2=0
    # 判断有没有相同的数据, 没有相同数据则返回0
    for i in range(len(fp_1)):
        if fp_1[i]==1:
            num1=num1+1
        if fp_2[i]==1:
            num2=num2+1
        if ((fp_1[i]==1) and (fp_2[i]==1)):
            common=common+1



    common_num = common
    user1_num = num1
    user2_num = num2

    res = float(common_num) / (user1_num + user2_num - common_num)

    return res




def get_fp_list(smiles_list):
    fp_list = []
    for s in smiles_list:
        try:
            fp_list.append(get_fingerpoint())
        except Exception as e:
            print(f'Cont gen fp : {s}')
            continue
    return fp_list
def get_smiles_list(file_path):
    import pandas as pd



    a = pd.read_csv(file_path)
    smiles=list(a.iloc[:,0])
    return smiles
def fp_to_victor(fp_list):
    fp_victor = []
    for fp_tem in fp_list :
        fp_filted=[]
        for i in fp_tem:
            fp_filted.append(int(i))
        fp_victor.append(fp_filted)
    return fp_victor

if __name__ =='__main__':


    file_gen='/home/th2024/PMMG/result/result_C1.0.csv'



    smiles_gen = get_smiles_list(file_gen)
    print(smiles_gen[0])

    fp_gen = get_fingerpoint(smiles_gen, method)
    fp_gen=fp_to_victor(fp_gen)
    num=0
    sim=0
    for i in range(len(fp_gen)):
        fp1=fp_gen[i]
        for fp2 in fp_gen[i+1:]:
            sim_tem = sim_tonimoto(fp1, fp2)
            sim = sim + sim_tem
            num = num + 1
    mean_sim=sim/num
    print(mean_sim)