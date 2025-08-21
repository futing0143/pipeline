#!/bin/bash

# 定义包含FASTQ文件的根目录
root_directory="/cluster/home/jwj/Project/Virus_HiC"

# 检查gzip是否安装
if ! command -v gzip &> /dev/null
then
    echo "gzip could not be found, please install it first."
    exit 1
fi

# 进入根目录
cd "$root_directory"

# 递归查找所有.fastq文件，并使用gzip进行压缩
find . -type f -name "*.fastq" -print0 | while IFS= read -r -d '' file
do
    # 去除文件名末尾的回车符
    file=$(echo "$file" | tr -d '\r')

    # 压缩文件并删除原始文件
    gzip -c "$file" > "${file}.gz" && 
    rm "$file" && 
    echo "Compressed and removed: $file"
done