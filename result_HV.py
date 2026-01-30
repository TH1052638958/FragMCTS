from pygmo import hypervolume
import numpy as np
import pandas as pd

#file_path='/home/th2024/result_DHODH/ReINVENT/result_new.csv'
#file_path='/home/th2024/result_GSK3b/PMMG/result_C1.0.csv'

file_path='/home/th2024/mctsllm/GSK3b_7target_fragment_3/result_43.0.csv'
#file_path='/home/th2024/result_DHODH/ReINVENT/score_normal_new.csv'
data=pd.read_csv(file_path)
score=[]
for i in range(len(data)):
    score.append(list(data.iloc[i,1:8]))#7:14/1:7
    #score.append(list(data.iloc[i, [3,4,5,6,7]]))  # 7:14/1:7
    #score.append(list(data.iloc[i, 1:3]))  # 7:14/1:7
    #score.append(list(data.iloc[i, [1,2,4,5,6,7,8]]))  # 7:14/1:7


score=np.array(score)
mask=np.all(score==0,axis=1)
filted_score=score[~mask]
score=filted_score
score=score*-1


print(score[0])

hv = hypervolume(score)
ref_point=[0]*len(score[0])
a=hv.compute(ref_point)
print(a)
import numpy as np
r=[]

for i in score:
    r.append(np.linalg.norm(i))

print(sum(r)/len(r))

