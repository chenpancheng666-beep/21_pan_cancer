#整理数据
# source("scripts/13_clean_data_all.R")

source("scripts/01_clean_data_genie.R")

#比较各个癌症类型的早发和晚发的生存情况
# source("scripts/12_survival.R")

#找GENIE数据的TMB拐点
source("scripts/02_TMB_genie.R")

#table1
source("scripts/01.1_table_one.R")

#比较GENIE数据的TMB
source("scripts/07_TMB_comparison.R")

#比较GENIE数据的早发和晚发的基因突变频率
source("scripts/08_gene_mutation_frequency.R")

#比较GENIE数据的早发和晚发的hotspot突变频率
source("scripts/09_hotspot_frequency.R")

source("scripts/08.1_sex_gene_mutation_frequency.R")

source("scripts/08.2_primary_race_gene_mutation_frequency.R")

source("scripts/14_signature_analyze.R")

source("scripts/21_globocan_and_figure1.R")

source("scripts/22_all_figures.R")

#EO/LO Actionable mutation覆盖率的比较
