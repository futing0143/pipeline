import os
import matplotlib.pyplot as plt
from Analysis2 import MultiMcoolReader


# 指定文件夹路径
folder_path = '/cluster/home/futing/Project/GBM/HiC/02data/0350k'


###Read muti Mcool files
reader = MultiMcoolReader(folder_path, 500000)
reader.extract_mcool_files()
reader.read_mcool_files()
coolers = reader.get_coolers()
countlist, ChromCountList = reader.count_values()
distanceCountList, distanceChromCountList, chromLens = reader.count_distance_interaction()
chromInteraction = reader.calculate_Chorm_interactions()
cellSimilarities, CellsEmbedding = reader.calculateAjcMatEmbadding()









pp=1



