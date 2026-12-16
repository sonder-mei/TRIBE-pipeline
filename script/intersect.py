from argparse import ArgumentParser
import pandas as pd
import numpy as np 
import glob
import os

if __name__ == '__main__':
    pd.set_option('display.max_columns', None)
    parser = ArgumentParser(description="intersect editing sites between different input")
    parser.add_argument("--input",nargs='+', help="input file", required=True, type=str)
    parser.add_argument("--output",help="output file", required=True, type=str)
    parser.add_argument("--samid",nargs='+', help="ID of samples", required=True, type=str)
    args = parser.parse_args()
    input=args.input
    output=args.output
    samid=args.samid
    
    datas=[]
    for i in range(len(samid)):
        file=input[i]
        data=pd.read_csv(file,header=0,index_col=(0,1),usecols=(0,2,3,9,10,11))
        print(data.shape)
        data.columns=[f"{samid[i]}_conf" if x=='conf' else x for x in data.columns]
        datas.append(data)
    concat_df=pd.concat(datas,axis=1,join='inner')
    concat_df.to_csv(output,index=True,header=True)
    