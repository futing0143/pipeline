#!/usr/bin/env python
#coding: utf-8
import sys
from itertools import islice

mydict = {}
#遍历从命令行传入的文件路径列表。sys.argv[1:] 获取命令行上除了脚本名之外的所有参数。
for a in sys.argv[1:]:
    c = open(a,'r')
    #使用 islice 对文件的每一行进行迭代，从第二行开始（跳过首行，因为通常首行是标题行）
    for line in islice(c,1,None):
        a = line.strip().split()
        key = a[0]
        value = a[5] #可以选择其他列 4:count 5:tpm 6:fpkm
        if key in mydict:
            mydict[key] = mydict[key] + '\t' + value
        else:
            mydict[key] = value
for key,value in mydict.items():
    print(key + '\t' + value)