import json
import pandas as pd
import argparse
parser = argparse.ArgumentParser(
        description="evaluate arg")
parser.add_argument('--filename',type=str,required=True)
parser.add_argument('--outfile',type=str,required=True)
args=parser.parse_args()
with open (args.filename) as fp:
    json_data = json.load(fp)
    print('这是读取到文件数据的数据类型：', type(json_data))
    keys=json_data.keys()
    print(keys)
    num=0
    smiles=[]
    allsmiles=json_data['allSmiles']
    for i in allsmiles:
        for j in i:
            num=num+1
            smiles.append(j)
    print(num)
    df=pd.DataFrame({'smiles':smiles}).to_csv(args.outfile,index=False)