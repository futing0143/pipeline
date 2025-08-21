#!/usr/bin/env python
#coding: utf-8
import sys
from itertools import islice

# 检查命令行参数数量
if len(sys.argv) < 3:
    print("Usage: python script.py <column_number> <file1> <file2> ...")
    sys.exit(1)

# 从命令行读取要处理的列号
column_number = int(sys.argv[1])  # 输入的列号就是减了1的

mydict = {}
# 遍历从命令行传入的文件路径列表，从第二个参数开始是文件列表
for file_path in sys.argv[2:]:
    with open(file_path, 'r') as c:
        # 使用 islice 对文件的每一行进行迭代，从第二行开始（跳过首行）
        for line in islice(c, 1, None):
            a = line.strip().split()
            key = a[0]
            value = a[column_number]  # 4:count 5:tpm 6:fpkm
            if key in mydict:
                mydict[key] = mydict[key] + '\t' + value
            else:
                mydict[key] = value

# 输出结果
for key, value in mydict.items():
    print(key + '\t' + value)
