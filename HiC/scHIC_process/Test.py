import os
import matplotlib.pyplot as plt
from Analysis import MultiMcoolReader, compare_dicts
from QCPlot import DrawCellInternerCount, DrawChromatainInternerCount, DrawDistanceCellInternerCount, DrawDistanceChromatainInternerCount
import pickle


# 指定文件夹路径
folder_path = '/Users/jiangwenjie/D/ScHIC_pipeline/scHiCTools/McoolFilesTest/'

"""
###Read muti Mcool files
reader = MultiMcoolReader(folder_path, 500000)
reader.extract_mcool_files()
reader.read_mcool_files()
coolers = reader.get_coolers()

#countlist 每个细胞多少个interaction; 
#ChromCountList 每个细胞的每个染色体多少个interaction。
countlist, ChromCountList = reader.count_values()

#distanceCountList 每个细胞多少个远端interaction; 
#distanceChromCountList 每个细胞的每个染色体多少个远端interaction
#chromLens 每个细胞的每个染色体长度
distanceCountList, distanceChromCountList, chromLens = reader.count_distance_interaction()

#chromInteraction 染色体间的interaction
chromInteraction = reader.calculate_Chorm_interactions()

#cellSimilarities 细胞间的"邻接矩阵"
#CellsEmbedding 每个细胞的embedding
cellSimilarities, CellsEmbedding = reader.calculateAjcMatEmbadding()

with open("coolers.pickle", "wb") as file:
    pickle.dump(coolers, file)

with open("countlist.pickle", "wb") as file:
    pickle.dump(countlist, file)

with open("ChromCountList.pickle", "wb") as file:
    pickle.dump(ChromCountList, file)

with open("distanceCountList.pickle", "wb") as file:
    pickle.dump(distanceCountList, file)

with open("distanceChromCountList.pickle", "wb") as file:
    pickle.dump(distanceChromCountList, file)

with open("chromLens.pickle", "wb") as file:
    pickle.dump(chromLens, file)

with open("chromInteraction.pickle", "wb") as file:
    pickle.dump(chromInteraction, file)

with open("cellSimilarities.pickle", "wb") as file:
    pickle.dump(cellSimilarities, file)

with open("CellsEmbedding.pickle", "wb") as file:
    pickle.dump(CellsEmbedding, file)
"""

file = open("coolers.pickle",'rb')
coolers = pickle.load(file)
file.close()

file = open("countlist.pickle",'rb')
countlist = pickle.load(file)
file.close()

file = open("ChromCountList.pickle",'rb')
ChromCountList = pickle.load(file)
file.close()

file = open("distanceCountList.pickle",'rb')
distanceCountList = pickle.load(file)
file.close()

file = open("distanceChromCountList.pickle",'rb')
distanceChromCountList = pickle.load(file)
file.close()

file = open("chromLens.pickle",'rb')
chromLens = pickle.load(file)
file.close()

file = open("chromInteraction.pickle",'rb')
chromInteraction = pickle.load(file)
file.close()

file = open("cellSimilarities.pickle",'rb')
cellSimilarities = pickle.load(file)
file.close()

file = open("CellsEmbedding.pickle",'rb')
CellsEmbedding = pickle.load(file)
file.close()

if compare_dicts(chromLens):

    ###绘制每个细胞的interaction情况
    # Fig.1 每个细胞的interaction的数目，以及在整个染色体的占比
    DrawCellInternerCount(CellCounts = countlist, ChromLenList = chromLens)

    ###绘制每个染色体的interaction情况
    # Fig.2 Cell Chromatain Outer Interactions
    # Fig.3 Chromatain Inner Interactions ChrXX - ChrXX
    # Fig.4 Chromatain Outer Interactions ChrXX - ChrYY
    DrawChromatainInternerCount(ChromIntraction = chromInteraction, ChromLenList = chromLens)

    #绘制每个细胞的远距离interaction情况
    # Fig.5 Cells Chromatain Interner distance interacions and Proporation
    DrawDistanceCellInternerCount(CellCounts = distanceCountList, ChromLenList = chromLens)

    #绘制每个染色体的远距离interaction情况
    # Fig.6 Chromatain distance Interactions
    DrawDistanceChromatainInternerCount(ChromatainCounts=distanceChromCountList, ChromLenList=chromLens)


    #### 聚类


