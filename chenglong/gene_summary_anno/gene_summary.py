#!/cluster/home/chenglong/miniconda3/bin/python3
# usage: /cluster/home/chenglong/pipeline_suc/gene_summary_anno/gene_summary.py [input gene_id file path (Entrez id)] [output gene summary path]
import sys
import time
from Bio import Entrez
import csv

Entrez.email = "1048925919@qq.com"
Entrez.api_key = "b75e070a646ab1a8ce5df19db8aecf9d8e09"
path1=sys.argv[1]
path2=sys.argv[2]


def get_summary(gene_id):
    record = Entrez.efetch(db="gene", id=gene_id,retmode='xml')
    res = Entrez.read(record)
    if 'Entrezgene_summary' in res[0]:
        summary = res[0]['Entrezgene_summary']
    else:
        summary = ""
    return summary

with open(path1,'r') as f:
    id_list = [i.replace('\n','') for i in f.readlines()]

summary=[]
j=0
len_id_list=len(id_list)

for id in id_list:
    summary.append(str(get_summary(id)))
    j+=1
    print(str(j)+"/"+str(len_id_list)+" done!")
    if j%10 == 0:
        time.sleep(1)


f1=open(path2,"w",newline="")
#f1.writelines([line+"\n" for line in summary])
writer=csv.writer(f1, delimiter="\t")
writer.writerows(list(zip(id_list,summary)))
f1.close()

