# nohup pipeline/postprocessing.sh 4DNESU36SE4V >> ctcf1_out.txt 2>&1 &
## 用于对 Hi-C 数据执行多种后处理步骤，包括识别拓扑关联域（TADs）
## 环结构以及进行聚集峰分析（Aggregate Peak Analysis，APA）
bdir=`dirname $0`
bname=$1
genome="hg38"
juiceDir="$bdir/extra/juicer"

refSeq=$bdir/ref/${genome}/${genome}.fa
genomePath=$bdir/ref/${genome}/${genome}.genome

hic_file_path=`ls -d $1/*.hic`
juicer_tools_path="$juiceDir/scripts/common/juicer_tools"


## Check that juicer_tools exists 
if [ ! -e "${juicer_tools_path}" ]; then
    echo "***! Can't find juicer tools in ${juicer_tools_path}";
    exit 1
fi

## Check that hic file exists    
if [ ! -e "${hic_file_path}" ]; then
    echo "***! Can't find inter.hic in ${hic_file_path}";
    exit 1
fi

echo -e "${juicer_tools_path} is post-processing Hi-C for ${refSeq}\nData read from ${hic_file_path}.\nMotifs read from ${bed_file_dir}\n"
echo -e "ARROWHEAD:\n"
${juicer_tools_path} arrowhead ${hic_file_path} ${hic_file_path%.*}"_contact_domains"
if [ $? -ne 0 ]; then
    echo "***! Problem while running Arrowhead";
    exit 1
fi
echo -e "\nHiCCUPS:\n"
if hash nvcc 2>/dev/null 
then 
    ${juicer_tools_path} hiccups ${hic_file_path} ${hic_file_path%.*}"_loops"
    if [ $? -ne 0 ]; then
	echo "***! Problem while running HiCCUPS";
	exit 1
    fi
else 
    echo "GPUs are not installed so HiCCUPs cannot be run";
fi

if [ -f ${hic_file_path%.*}"_loops/merged_loops.bedpe" ]
then
    echo -e "\nAPA:\n"
    ${juicer_tools_path} apa ${hic_file_path} ${hic_file_path%.*}"_loops/merged_loops.bedpe" ${hic_file_path%.*}"_apa_results"
    echo -e "\n(-: Feature annotation successfully completed (-:"
else
  # if loop lists do not exist but Juicer Tools didn't return an error, likely 
  # too sparse
    echo -e "\n(-: Postprocessing successfully completed, maps too sparse to annotate or GPUs unavailable (-:"
fi
