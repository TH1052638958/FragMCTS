import pandas as pd




#input_file='/home/th2024/mctsllm/GSK3b_dual_target_fragment_2/result_103.0.csv'
#input_file='/home/th2024/mctsllm/GSK3b_7target_fragment_1/result.csv'
#input_file='/home/th2024/result_GSK3b/PMMG/result_C1.0.csv'
#input_file='/home/th2024/result_GSK3b/ReINVENT/score_normal.csv'
#input_file='/home/th2024/result_GSK3b/ParetoDrug/score_normal.csv'
#input_file='/home/th2024/result_GSK3b/MARS/score_normal.csv'
#input_file='/home/th2024/result_GSK3b/AIxFuse/score_normal.csv'

# file_list=['/home/th2024/result_DHODH_1/ours/pf.csv','/home/th2024/result_DHODH/CombiMCTS/pf.csv','/home/th2024/result_DHODH/AIxFuse/pf.csv',
#            '/home/th2024/result_DHODH/JTVAE/pf.csv','/home/th2024/result_DHODH/MARS/pf.csv','/home/th2024/result_DHODH/ParetoDrug/pf.csv',
#            '/home/th2024/result_DHODH/ReINVENT/pf.csv','/home/th2024/result_DHODH/PMMG/pf.csv']
# file_list=['/home/th2024/result_DHODH/ours_7_target/pf.csv','/home/th2024/result_DHODH/CombiMCTS/pf.csv','/home/th2024/result_DHODH/AIxFuse/pf.csv',
#            '/home/th2024/result_DHODH/JTVAE/pf.csv','/home/th2024/result_DHODH/MARS/pf.csv','/home/th2024/result_DHODH/ParetoDrug/pf.csv',
#            '/home/th2024/result_DHODH/ReINVENT/pf.csv','/home/th2024/result_DHODH/PMMG/pf.csv']
file_list=['/home/th2024/mctsllm/GSK3b_7target_fragment_1/pf.csv','/home/th2024/result_GSK3b/CombiMCTS/pf.csv','/home/th2024/result_GSK3b/AIxFuse/pf.csv',
           '/home/th2024/result_GSK3b/JTVAE/pf.csv','/home/th2024/result_GSK3b/MARS/pf.csv','/home/th2024/result_GSK3b/ParetoDrug/pf.csv',
           '/home/th2024/result_GSK3b/ReINVENT/pf.csv','/home/th2024/result_GSK3b/PMMG/pf.csv']
# file_list=['/home/th2024/mctsllm/GSK3b_dual_target_fragment_2/pf.csv','/home/th2024/result_GSK3b/CombiMCTS/pf.csv','/home/th2024/result_GSK3b/AIxFuse/pf.csv',
#            '/home/th2024/result_GSK3b/JTVAE/pf.csv','/home/th2024/result_GSK3b/MARS/pf.csv','/home/th2024/result_GSK3b/ParetoDrug/pf.csv',
#            '/home/th2024/result_GSK3b/ReINVENT/pf.csv','/home/th2024/result_GSK3b/PMMG/pf.csv']


#div
# from evaluate_div import calculate_diversity
# for input_file in file_list:
#     df = pd.read_csv(input_file)
#
#     smiles=list(df.iloc[:,0])
#     div=calculate_diversity(smiles)
#
#
#     print(div[1])

#SR

for input_file in file_list:
    df = pd.read_csv(input_file)
    thread_list=[0.4,0.4,0.2,0.2,0.2,0.2,0.2]
    #thread_list = [0.4, 0.4]
    if len(thread_list)==2:
        thread = thread_list
    else:
        if len(df.iloc[1, :]) == 9:
            thread=[thread_list[0],thread_list[1],0,thread_list[2],thread_list[3],thread_list[4],thread_list[5],thread_list[6]]
        else:
            thread=thread_list


    num_objective=len(thread)



    objective=[]
    smiles=list(df.iloc[:,0])
    fag=list(df['IS_PARETO_FRONT'])
    total_num=len(smiles)
    pareto_num=0
    success_num=0
    avg_tem=[]
    for i in range(num_objective):
        objective.append(list(df.iloc[:,i+1]))
    for i in objective:
        avg_tem.append(sum(i)/len(i))

    for i in range(total_num):
        if fag[i]==0:
            continue

        pareto_num+=1
        label = 1
        for j in range(num_objective):
            t=thread[j]
            score=objective[j][i]
            if score<t:
                label=0
                break

        success_num=success_num+label

    print(success_num/pareto_num)


