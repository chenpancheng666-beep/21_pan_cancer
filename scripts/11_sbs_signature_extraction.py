# =============================================================================
# SBS 突变特征提取与分配流水线
# 基于 SigProfiler 工具套件
# 适用场景：肿瘤样本 VCF 文件 → 提取突变特征 → 与 COSMIC 数据库比对
# =============================================================================
# 依赖安装（首次使用前在终端执行）：
# 在终端中运行（不是 Python 里）
# /Users/cpc/Research/21_pan_cancer/.venv/bin/pip install SigProfilerMatrixGenerator
# /Users/cpc/Research/21_pan_cancer/.venv/bin/pip install SigProfilerExtractor
# /Users/cpc/Research/21_pan_cancer/.venv/bin/pip install SigProfilerAssignment
# =============================================================================


# ─────────────────────────────────────────────────────────────────────────────
# 第一步：安装参考基因组
# 说明：SigProfiler 需要参考基因组来确定每个变异位点的三碱基上下文（trinucleotide context）
#       例如：A[C>T]G 表示 C→T 突变，左侧为 A，右侧为 G
#       参考基因组文件较大（约 800 MB），只需安装一次，后续步骤自动调用
# ─────────────────────────────────────────────────────────────────────────────

# from SigProfilerMatrixGenerator import install as genInstall
# genInstall.install('GRCh37', rsync=False, bash=True)

# from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as matGen
# matrices = matGen.SigProfilerMatrixGeneratorFunc("test",
#                                                   "GRCh37", 
#                                                   "/Users/cpc/Research/21_pan_cancer/data/processed/test",
#                                                   plot=True, 
#                                                   exome=False, 
#                                                   bed_file=None, 
#                                                   chrom_based=False, 
#                                                   tsb_stat=False, 
#                                                   seqInfo=False, 
#                                                   cushion=100)

# ─────────────────────────────────────────────────────────────────────────────
# 第二步：De Novo 突变特征提取（核心步骤）
# 说明：使用 NMF（非负矩阵分解）算法，从样本突变数据中从头提取突变特征
#       流程：VCF → 96通道突变矩阵（SBS96）→ NMF分解 → 候选特征集合
#       输出：不同特征数 k（min~max）对应的所有分解方案，存于 All_Solutions 目录
# ─────────────────────────────────────────────────────────────────────────────

from SigProfilerExtractor import sigpro as sig

sig.sigProfilerExtractor(
    input_type="matrix",
    output="/Users/cpc/Research/21_pan_cancer/data/processed/results/",
    input_data="/Users/cpc/Research/21_pan_cancer/data/processed/test/output/SBS/test.SBS96.all",
    # 👆 改为具体文件名，通常是 <project_name>.SBS96.all
    reference_genome="GRCh37",
    opportunity_genome="GRCh37",
    context_type="96",
    exome=False,
    minimum_signatures=1,
    maximum_signatures=15,
    nmf_replicates=100,
    cpu=-1,
    gpu=False
)

# # ─────────────────────────────────────────────────────────────────────────────
# # 第三步：选取最优特征数量
# # 说明：第二步生成了 k=1,2,...,10 共 10 套方案，此步骤根据稳定性和重建误差
# #       自动选出最佳的特征数 k，并生成可视化选择图（Selection_Plot）
# #       判断标准：稳定性（各次 NMF 结果的一致性）越高越好，重建误差越低越好
# #。     这一步可以不做！
# # ─────────────────────────────────────────────────────────────────────────────

# from SigProfilerExtractor import estimate_best_solution as ebs

# ebs.estimate_solution(
#     base_csvfile       = "/Users/cpc/Research/21_pan_cancer/data/processed/results/All_solutions_stat.csv",  # 第二步生成的统计汇总文件
#     All_solution       = "/Users/cpc/Research/21_pan_cancer/data/processed/results/All_Solutions",           # 第二步生成的所有方案目录
#     genomes            = "/Users/cpc/Research/21_pan_cancer/data/processed/results/Samples.txt",             # 第二步生成的样本突变矩阵
#     output             = "/Users/cpc/Research/21_pan_cancer/data/processed/results",           # 最优解和选择图的输出目录
#     title              = "Selection_Plot",          # 输出图片的标题
#     stability          = 0.8,                       # 平均稳定性阈值，低于此值的方案不被选取（0~1）
#     min_stability      = 0.2,                       # 单个特征的最低稳定性要求
#     combined_stability = 1.0,                       # 综合稳定性阈值（stability + min_stability 之和）
#     allow_stability_drop = False,                   # 是否允许在误差下降时接受稳定性略有下降的方案
#     exome              = True                       # 与第二步保持一致
# )

# # ─────────────────────────────────────────────────────────────────────────────
# # 第四步 A：COSMIC 数据库比对（cosmic_fit）
# # 说明：将样本突变谱直接与 COSMIC 已知特征数据库进行拟合
# #       输出每个样本中各 COSMIC 特征的暴露量（活动度）
# #       适用场景：希望直接解读已知生物学机制时使用
# # ─────────────────────────────────────────────────────────────────────────────

# import SigProfilerAssignment as spa
# from SigProfilerAssignment import Analyzer as Analyze

# Analyze.cosmic_fit(
#     samples    = "/Users/cpc/Research/21_pan_cancer/output/sigprofiler/SBS96/Samples.txt",  # 突变矩阵文件（第二步输出）
#     output     = "/Users/cpc/Research/21_pan_cancer/output/sigprofiler/cosmic_fit",         # 结果输出目录
#     input_type = "matrix",           # 输入类型："matrix" 或 "vcf"
#     context_type = "96",             # 突变上下文类型，SBS 分析用 "96"
#     collapse_to_SBS96 = True,        # 将高维特征压缩至标准 SBS96 格式
#     cosmic_version = 3.4,            # COSMIC 特征数据库版本（推荐使用最新版）
#     exome = True,                    # 外显子组数据设为 True
#     genome_build = "GRCh37",         # 参考基因组版本

#     # 排除与本研究无关的特征组，减少假阳性
#     # 根据肿瘤类型取消注释或添加需要排除的类别
#     exclude_signature_subgroups = [
#         # "MMR_deficiency_signatures",    # 错配修复缺陷（如结直肠癌中常见，按需保留）
#         # "POL_deficiency_signatures",    # DNA 聚合酶缺陷
#         # "HR_deficiency_signatures",     # 同源重组缺陷（如 BRCA1/2 突变）
#         "BER_deficiency_signatures",      # 碱基切除修复缺陷
#         "Chemotherapy_signatures",        # 化疗药物相关特征（排除治疗干扰）
#         "Immunosuppressants_signatures",  # 免疫抑制剂相关
#         "Treatment_signatures",           # 其他治疗相关
#         "APOBEC_signatures",              # APOBEC 酶相关（主要见于乳腺癌、肺癌等）
#         "Tobacco_signatures",             # 烟草暴露相关（主要见于肺癌）
#         "UV_signatures",                  # 紫外线相关（主要见于皮肤癌）
#         "AA_signatures",                  # 马兜铃酸相关
#         # "Colibactin_signatures",         # 大肠杆菌素相关（结直肠癌中可能相关，按需保留）
#         "Artifact_signatures",            # 技术假象特征（建议始终排除）
#         "Lymphoid_signatures",            # 淋巴细胞相关（主要见于血液肿瘤）
#     ],

#     signature_database               = None,   # 自定义特征数据库路径，None 表示使用 COSMIC 官方库
#     export_probabilities             = False,  # 是否输出每个突变归属各特征的概率
#     export_probabilities_per_mutation= False,  # 是否输出每个突变位点的特征归属概率
#     make_plots                       = True,   # 生成可视化结果图
#     sample_reconstruction_plots      = True,   # 生成每个样本的突变谱重建对比图
#     verbose                          = False   # 是否输出详细运行日志
# )
from SigProfilerAssignment import Analyzer as Analyze

Analyze.cosmic_fit(
    samples="/Users/cpc/Research/21_pan_cancer/data/processed/test/output/SBS/test.SBS96.all",
    output="/Users/cpc/Research/21_pan_cancer/results/assignment",
    input_type="matrix",
    context_type="96",
    genome_build="GRCh37",
    cosmic_version=3.5,
    exome=False,
    collapse_to_SBS96=True,
    nnls_add_penalty=0.05,
    nnls_remove_penalty=0.01,
    make_plots=True,
    verbose=True,
    cpu=-1
)

# # ─────────────────────────────────────────────────────────────────────────────
# # 第四步 B：De Novo 特征拟合（denovo_fit）
# # 说明：用第二步中从头提取的自定义特征来拟合样本
# #       输出每个样本中每个 de novo 特征的暴露量
# #       适用场景：希望用自己数据提取的特征（而非 COSMIC）来解释样本时使用
# # ─────────────────────────────────────────────────────────────────────────────

# Analyze.denovo_fit(
#     samples    = "/Users/cpc/Research/21_pan_cancer/output/sigprofiler/SBS96/Samples.txt",   # 突变矩阵文件
#     output     = "/Users/cpc/Research/21_pan_cancer/output/sigprofiler/denovo_fit",           # 结果输出目录
#     input_type = "matrix",                            # 输入类型
#     # 指定第二步提取的特征文件，此处示例使用 k=4 的方案
#     signatures   = "/Users/cpc/Research/21_pan_cancer/output/sigprofiler/SBS96/All_Solutions/SBS96_4_Signatures/Signatures/SBS96_S4_Signatures.txt",
#     genome_build = "GRCh37"
# )


# # ─────────────────────────────────────────────────────────────────────────────
# # 第四步 C：分解拟合（decompose_fit）
# # 说明：先将 de novo 特征分解为 COSMIC 已知特征的线性组合，再拟合样本
# #       相当于"翻译"：把自提取特征解释为已知生物学机制
# #       适用场景：想知道 de novo 特征对应哪些 COSMIC 特征时使用
# #       输出：de novo 特征的 COSMIC 分解结果 + 样本层面的特征暴露量
# # ─────────────────────────────────────────────────────────────────────────────

# Analyze.decompose_fit(
#     samples    = "/Users/cpc/Research/21_pan_cancer/data/processed/maf_genie_small",          # 可直接输入 VCF 目录
#     output     = "/Users/cpc/Research/21_pan_cancer/output/sigprofiler/decompose_fit",
#     input_type = "vcf",                       # 此处演示 vcf 输入（也可用 matrix）
#     # 同样指定 de novo 提取的特征文件
#     signatures   = "/Users/cpc/Research/21_pan_cancer/output/sigprofiler/SBS96/All_Solutions/SBS96_4_Signatures/Signatures/SBS96_S4_Signatures.txt",
#     genome_build = "GRCh37"
# )