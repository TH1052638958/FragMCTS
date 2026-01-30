import os.path

import pandas as pd
from rdkit import DataStructs,Chem
from rdkit.Chem import AllChem
import numpy as np
from rdkit.Chem import MACCSkeys


from tools import get_fingerpoint
# method=['MACCS','Topological','Morgan','Avalon']
method='MACCS'

def get_fp_list(smiles_list):
    fp_list = []
    for s in smiles_list:
        try:
            fp_list.append(get_fingerpoint(s))
        except Exception as e:
            print(f'Cont gen fp : {s}',e)
            continue
    return fp_list
def get_smiles_list(file_path):
    import pandas as pd



    a = pd.read_csv(file_path)
    smiles=list(a.iloc[:,0])
    sl=[]
    for s in smiles:
        if len(s)>500:
            continue
        else:
            sl.append(s)
    smiles=sl
    return smiles

if __name__ =='__main__':
    # file_list=['/home/th2024/CombiMOTS/result/DHODH.csv']
    # file_list=['/home/th2024/result_DHODH/CombiMCTS/score_normal_new.csv']
    #file_list = ['/home/th2024/result_DHODH/CombiMCTS/score_normal_new.csv']
    #out_dir='/home/th2024/result_DHODH/CombiMCTS/'
    file_list=['/home/th2024/result_DHODH/CombiMOTS/pf.csv']
    out_dir = '/home/th2024/result_DHODH/CombiMOTS/'


    #good=['NC(C(C=CC=C1)=C1N=N2)=C2C3=CC=CC(C4=NC5=C(N=N4)C6=C5C=CC=C6)=C3','NC1=CC(C(C(C2=CC=C(CC3=C(O)C(NC4=C5C=CC(O)=C4)=C5C=C3)C=C2)N6)=O)=C6C=N1']

    #good=['C1=CC=C(C=C1)[C@H]([C@@H]2[C@H]([C@H]([C@@H](O2)N3C=NC4=C(N=CN=C43)N)O)O)O']
    #good=[]
    fp=[]
    label=[]
    num=[]
    pf_fag=[]
    for i in range(len(file_list)):
        file_path_init = file_list[i]
        smiles_init = get_smiles_list(file_path_init)
        pf_fag=list(pd.read_csv(file_path_init)['IS_PARETO_FRONT'])
        #debug begin
        # if i==2:
        #     smiles_init=smiles_init[:100]
        #debug end
        fp_init = get_fingerpoint(smiles_init, method)
        label_tem=i
        label_init = [label_tem for j in fp_init]
        num.append(len(label_init))
        fp=fp+fp_init
        label=label+label_init
    #add good

    fp_victor=[]

    for fp_tem in fp :
        fp_filted=[]
        for i in fp_tem:
            fp_filted.append(int(i))
        fp_victor.append(fp_filted)
    fp=fp_victor

    begin1=0
    begin2=2000
    begin3=4000
    begin4=6000





    #pca
    # from sklearn.decomposition import PCA
    #
    # import matplotlib.pyplot as plt
    #
    # pca = PCA(n_components=2)
    # X=fp
    #
    # Xt = pca.fit_transform(X)
    # x_tsne=Xt
    #
    #
    # X_1=Xt[begin1:begin2-1,0]
    # Xt_1=Xt[begin1:begin2-1,1]
    # label_1=['indigo' for i in X_1]
    # X_2 = Xt[begin2:,0]
    # Xt_2 = Xt[begin2:, 1]
    # label_2 = ['yellow' for i in X_2]
    #
    # X1=np.concatenate((X_1,X_2))
    # Xt1=np.concatenate((Xt_1,Xt_2))
    # label1=label_1+label_2
    #
    #
    #
    # #0:black 1:yellow 2:green
    # plot = plt.scatter(X1, Xt1,c=label1,s=10)
    # plt.legend(handles=plot.legend_elements()[0],
    #            )
    #
    # plt.show()


    #tsne

    import matplotlib.pyplot as plt

    from sklearn.manifold import TSNE


    tsne = TSNE(n_components=2)

    x =np.array(fp)

    x_tsne = tsne.fit_transform(x)
    #pf
    X_P=[]
    Xt_P=[]
    label_P=[]
    for i in range(len(pf_fag)):
        if pf_fag[i] ==1:
            X_P.append(x_tsne[i,0])
            Xt_P.append(x_tsne[i,1])
            label_P.append('m')
    X_P=np.array(X_P)
    Xt_P=np.array(Xt_P)

    # #第一部分 lmlf
    X_1=x_tsne[begin1:begin2-1,0]
    Xt_1=x_tsne[begin1:begin2-1,1]

    label_1=['orange' for i in X_1]

    #第二部分 ours
    X_2 = x_tsne[begin2:,0]
    Xt_2 = x_tsne[begin2:, 1]
    label_2 = ['steelblue' for i in X_2]

    x_tsne = tsne.fit_transform(x)
    # #第3部分 lmlf
    X_3 = x_tsne[begin3:begin4 - 1, 0]
    Xt_3 = x_tsne[begin3:begin4 - 1, 1]

    label_3 = ['red' for i in X_3]
    # 第4部分 ours
    X_4 = x_tsne[begin4:, 0]
    Xt_4 = x_tsne[begin4:, 1]
    label_4 = ['black' for i in X_4]
    size = 1
    #1
    plot=plt.scatter(X_1,Xt_1,s=size,c=label_1,label='Phase 1')
    plot = plt.scatter(X_P, Xt_P, s=size, c=label_P, label='Pareto Front')


    out_file = os.path.join(out_dir, 'result_pf_1.png')
    plt.legend(loc='lower left', frameon=False)
    plt.xticks([])
    plt.yticks([])
    plt.savefig(out_file, dpi=400,bbox_inches='tight')
    plt.show()

    #2
    plot=plt.scatter(X_1,Xt_1,s=size,c=label_1,label='Phase 1')
    plot = plt.scatter(X_2, Xt_2, s=size, c=label_2, label='Phase 2')
    plot = plt.scatter(X_P, Xt_P, s=size, c=label_P, label='Pareto Front')


    out_file = os.path.join(out_dir, 'result_pf_2.png')
    plt.legend(loc='lower left', frameon=False)
    plt.xticks([])
    plt.yticks([])
    plt.savefig(out_file, dpi=400,bbox_inches='tight')
    plt.show()

    #3
    plot=plt.scatter(X_1,Xt_1,s=size,c=label_1,label='Phase 1')
    plot = plt.scatter(X_2, Xt_2, s=size, c=label_2, label='Phase 2')
    plot = plt.scatter(X_3, Xt_3, s=size, c=label_3, label='Phase 3')
    plot = plt.scatter(X_P, Xt_P, s=size, c=label_P, label='Pareto Front')


    out_file = os.path.join(out_dir, 'result_pf_3.png')
    plt.legend(loc='lower left', frameon=False)
    plt.xticks([])
    plt.yticks([])
    plt.savefig(out_file, dpi=400,bbox_inches='tight')
    plt.show()
    #4
    plot=plt.scatter(X_1,Xt_1,s=size,c=label_1,label='Phase 1')
    plot = plt.scatter(X_2, Xt_2, s=size, c=label_2, label='Phase 2')
    plot = plt.scatter(X_3, Xt_3, s=size, c=label_3, label='Phase 3')
    plot = plt.scatter(X_4, Xt_4, s=size, c=label_4, label='Phase 4')
    plot = plt.scatter(X_P, Xt_P, s=size, c=label_P, label='Pareto Front')


    out_file = os.path.join(out_dir, 'result_pf_4.png')
    plt.legend(loc='lower left', frameon=False)
    plt.xticks([])
    plt.yticks([])
    plt.savefig(out_file, dpi=400,bbox_inches='tight')
    plt.show()




    # X1=np.concatenate((X_1,X_P))
    # Xt1=np.concatenate((Xt_1,Xt_P))
    # label1=label_1+label_P
    #
    # size=1
    # plot = plt.scatter(X1, Xt1,s=size,c=label1)
    # plt.legend(handles=plot.legend_elements(),labels=['Phase 1','Pareto Front']
    #            )
    # plt.xticks([])
    # plt.yticks([])
    # out_file=os.path.join(out_dir,'result_pf_1.png')
    # plt.savefig(out_file,dpi=400)
    #
    # #plt.xlim(-80,80)
    # #plt.ylim(-70,65)
    # plt.show()
    #
    #
    #
    # X1=np.concatenate((X_1,X_2,X_P))
    # Xt1=np.concatenate((Xt_1,Xt_2,Xt_P))
    # label1=label_1+label_2+label_P
    #
    # size=1
    # plot = plt.scatter(X1, Xt1,s=size,c=label1)
    # plt.legend(handles=plot.legend_elements(),labels=['Phase 1','Phase 2','Pareto Front']
    #            )
    # plt.xticks([])
    # plt.yticks([])
    # out_file = os.path.join(out_dir, 'result_pf_2.png')
    # plt.savefig(out_file, dpi=400)
    #
    # #plt.xlim(-80,80)
    # #plt.ylim(-70,65)
    # plt.show()
    #
    #
    #
    # X1=np.concatenate((X_1,X_2,X_3,X_P))
    # Xt1=np.concatenate((Xt_1,Xt_2,Xt_3,Xt_P))
    # label1=label_1+label_2+label_3+label_P
    #
    # size=1
    # plot = plt.scatter(X1, Xt1,s=size,c=label1)
    # plt.legend(handles=plot.legend_elements(),labels=['Phase 1','Phase 2','Phase 3','Pareto Front']
    #            )
    # plt.xticks([])
    # plt.yticks([])
    # out_file = os.path.join(out_dir, 'result_pf_3.png')
    # plt.savefig(out_file, dpi=400)
    #
    # #plt.xlim(-80,80)
    # #plt.ylim(-70,65)
    # plt.show()
    # # plot = plt.scatter(X_2, Xt_2,s=size, c=label_2)
    # # plt.legend(handles=plot.legend_elements()[0],
    # #            )
    # #
    # # #plt.ylim(-70,65)
    # # plt.show()
    #
    #
    # X1=np.concatenate((X_1,X_2,X_3,X_4,X_P))
    # Xt1=np.concatenate((Xt_1,Xt_2,Xt_3,Xt_4,Xt_P))
    # label1=label_1+label_2+label_3+label_4+label_P
    #
    # size=1
    # plot = plt.scatter(X1, Xt1,s=size,c=label1)
    # plt.legend(handles=plot.legend_elements(),labels=['Phase 1','Phase 2','Phase 3','Phase 4','Pareto Front']
    #            )
    # plt.xticks([])
    # plt.yticks([])
    # out_file = os.path.join(out_dir, 'result_pf_4.png')
    # plt.savefig(out_file, dpi=400)
    #
    # #plt.xlim(-80,80)
    # #plt.ylim(-70,65)
    # plt.show()




