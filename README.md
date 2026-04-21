Long-Read TR Aligner (基于 TRF 引导的长读长串联重复区域比对工具)

本项目是一款针对第四代长读长靶向测序数据（如 Oxford Nanopore 或 PacBio）优化的序列比对工具。它专门解决了在处理包含复杂串联重复序列（Tandem Repeats, TR）的基因组区域时，传统比对工具容易产生大量碎片化空位（Gaps）的问题。



通过集成 Tandem Repeats Finder (TRF) 并结合侧翼序列锚定（Flanking Anchor）与周期感知（Period-aware）的动态规划算法，本工具能显著提升重复区域的比对精确度。

核心特性

TRF 引导扫描：自动调用 TRF 识别参考基因组中的串联重复目标区域，作为比对的先验信息。



侧翼锚定定位：利用目标区域两侧的侧翼序列（Flanking）进行模糊搜索，在极高错误率的 Long-reads 中精准锁定重复区域坐标。



周期感知动态规划：自研周期敏感型 DP 算法，对长度为重复单元周期倍数的空位（Gap）减免惩罚，有效抑制由于测序随机误差导致的“小黑线（微小插入/缺失）”。



多进程并行计算：基于 ProcessPoolExecutor 充分利用多核 CPU，大幅缩短大规模 Reads 的处理时间。



高度兼容的 SAM 输出：支持 Soft-clipping (S) 截断，自动识别反向互补链（Flag 16），并添加自定义标签 XP:i 以记录重复单元周期，方便在 IGV (Integrative Genomics Viewer) 中进行可视化分析。

项目结构

main.py: 程序入口，负责处理命令行参数。



sequence\_aligner.py: 核心算法库，包含周期感知比对逻辑及反向互补处理。



alignment\_interface.py: 高级接口，负责 TRF 扫描调度与比对任务流转。



file\_utils.py: 文件 I/O 工具，处理 FASTA 读取及标准 SAM/文本结果导出。

环境依赖与安装

1\. 软件环境

Python 3.7+



外部工具：Tandem Repeats Finder (TRF) (需确保 trf 命令已添加至系统环境变量 PATH 中)

安装 Python 依赖

pip install edlib biopython

使用指南

python main.py --query ./data/reads.fasta --reference ./data/ref.fasta --output ./results --threads 8

常用参数说明

参数,简写,默认值,描述

\--query,-q,(必填),输入的 Reads 序列 (FASTA 格式)

\--reference,-r,(必填),参考基因组/靶向区域序列 (FASTA 格式)

\--output,-o,alignment\_results,结果输出文件夹路径

\--threads,-t,4,使用的 CPU 核心数

\--flank-len,,30,用于定位重复区域的侧翼序列长度

\--match,,2,匹配得分 (Positive integer)

\--mismatch,,-4,不匹配惩罚 (Negative integer)

\--gap-open,,-10,空位开启惩罚

\--gap-extend,,-1,空位延伸惩罚

结果输出

程序运行结束后，将在指定的输出目录中生成以下文件：



alignments.sam: 标准比对文件。包含 XP:i 标签展示重复周期，已针对 IGV 渲染优化。



alignments.txt: 文本格式的双序列比对详情，适合快速人工核对比对效果。



summary.txt: 统计摘要，包含平均相似度（Identity）等数据。

开发者注释

反向互补识别：本工具会自动检测 Read 的方向。如果反向互补序列的比对得分更高，工具会自动翻转序列并在 SAM 文件中标记 Flag 16，解决 IGV 中常见的一半 Reads 错位问题。



性能优化：核心 DP 算法已摒弃 Numpy 标量遍历，采用纯 Python 原生列表优化，在长序列处理上速度提升显著。



