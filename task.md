# 开发任务需求与计划
## 最终目标
做实验，完成CS290Y Project Guidelines.docx（选择的方向为option1）中要求的任务。


## 任务提示
1. 请你不要尝试一次性去大篇幅地修改代码。
2. 我将根据你的完成情况逐步修改“【任务步骤】”，如果完成的好的步骤，我会在步骤条目后添加特殊标记“【passed】”，完成的不好的步骤，我可能会直接删除该步骤。你只需要处理步骤条目后无特殊标记的步骤。
3. 在完成新任务后, 没有生成命令, 不要生成新的md文件, 不要修改本文件, 仅更新taskREADME.md。

## 注意事项
1. 使用到的模型尽量下载到本地。
2. 运行实验时，尽量给出命令让我去运行，不要私自运行。
3. 需要输出时使用$humanizer-zh 和$anti-defensive-writing:anti-defensive-writing skill(英文使用$humanizer:humanizer 和$anti-defensive-writing:anti-defensive-writing-en)进行写作。

## 环境
现在所处环境为本机的windows环境(不能GPU测试)，部署好代码我会将其放置服务器端HPC进行运行，写出pbs脚本使用singularrity环境进行运行，使用hpc集群中V100 GPU进行实验。
pbs运行脚本最大调度资源2个任务，2个GPU, 16核CPU, 内存64G, 时间30h。

### 1 【passed】
我会将code放进服务器端的/home_data/home/sist/weifs2024/Codes/fsz/ai4bio/，帮忙按照下面步骤部署项目：
1. 给出搭建singularity环境sh脚本。
2. 按照code\plan.md和code\implementation.md部署代码。
3. 给出pbs提交任务脚本(参考code\project_ai4bio.pbs)。
完成任务后，我会将结果回传，然后后面再根据结果，写report。
code中要写和维护自己的README.md。

### 2【passed】
接下来进行写报告，一定要使用$humanizer-zh 和$anti-defensive-writing:anti-defensive-writing skill(英文使用$humanizer:humanizer 和$anti-defensive-writing:anti-defensive-writing-en) 进行写作，先写中文版（report/cn），后面等我指示再写英文版（report/en），可以在论文里面放一些插图，然后关于论文中的插图，可以是通过原始数据生成的数据分析图（python程序生成），也可以是示意图（调用gpt-image2-skill skill生成或者生成html形式）。
分成多个tex文件写，main.tex（包含abstract）, introduction.tex, related_work.tex, method.tex, exp.tex，conclusion.tex.
引用的文件使用bib文件管理。

### 3【passed】
按照CS290Y_2026_ProjectScoringScheme.pdf的要求，设当修改report（本人房仕章 2026E8018482015），以及写一个项目README.md（包括中文版README-cn.md）。还要更新一下code\README.md，详细一点，介绍数据集构建及实验过程，以及如何在普通linux环境复现。

### 4【passed】
探究结构特征带来的作用，使用不同的模态融合方式，不要直接拼接呢？部署代码，我运行完结果回传，然后补充进报告。
