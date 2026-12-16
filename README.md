# D2B 还原氨化公开模型
先双击 TestRA.html，本地浏览器运行，不联网。下拉选 BB 和条件，点击核对实测值。内置 heldout 的 100 棵树和测试特征，启动校验全部预测。第一条应为 44.85%，实测 89%。仅供回放 272 条留出实验。

## Python
解压后在 D2B 目录打开终端。推荐 Python 3.12，先建独立环境 python -m venv .venv，macOS/Linux 执行 source .venv/bin/activate，Windows cmd 执行 .venv\Scripts\activate.bat。仅加载可信 joblib 文件。

    python -m pip install -r requirements.txt
    python verify.py
    python ra.py test
    python ra.py predict heldout example.csv my_test.csv
    python ra.py predict full example.csv my_predictions.csv

test 用 heldout.joblib 复测 test.csv，写入 metrics.csv、predictions.csv、bb_error.csv。rerun.csv 为无标签预测参考。full.joblib 在所有数据上拟合，full_example.csv 只是调用演示。seen_BB 仅表示结构见过，max_similarity 是和训练 BB 的最大 Morgan 512 位 Tanimoto 相似度，不能当置信概率。pred_pct 是 UV 近似转化率。

复制 example.csv 保留一行或多行，UTF-8。scaffold smiles 固定星形孢菌素，BB smiles 为醛或酮，AcOH_eq 为 1/3/5，TTIP_eq 为 1/2/3/5，concentration_mM 为 50/100，solvent 为 DMA/NMP。结构需可解析，数字不要带单位。仅对羰基做初筛，不能识别全部位点歧义。额外列忽略。改变核心骨架、溶剂或条件范围会报错。公开实验不能证明对新骨架、13 类反应、DP PDA 或分离产率有效。

## 复现
在副本运行，下列操作会覆盖原结果。

    python ra.py train
    python demo.py
    python verify.py

RA.xlsx 是原始 Supplementary Data 1，DOI https://doi.org/10.1038/s44160-023-00351-1
下载 https://static-content.springer.com/esm/art%3A10.1038%2Fs44160-023-00351-1/MediaObjects/44160_2023_351_MOESM2_ESM.xlsx
仅读第 2、3 张表。第二组按论文中的同一核心赋值。按单元格实际单位 mM 读取浓度。直接读取 Approx. % Conv.。records.csv 标记原表、Excel 行号和划分，excluded.csv 为两个空标签。保留 16 条重复配方测量，评估按记录加权，重复测量不是独立 BB。固定一个随机种子 42，开发集 48 BB、测试 14 BB；不代表跨实验室独立验证。
输入包括 MW、LogP、TPSA、氢键供受体、环数、可旋转键、sp3 碳比例、5 个 SMARTS 计数和 4 个条件。选择性拼接半径 2 的 512 位 Morgan 指纹。两种树模型各 100 棵，叶节点最少 1、4、12。search.csv 为 12 组开发集五折折外得分，folds.csv 为胜出模型的折号和预测。train.log、retest.log 为运行记录。条件均值按四种条件完全匹配后取开发集均值。测试 MAE 23.58、RMSE 30.49 个百分点，R² 0.431。第二表表现差，参阅 PPT。测试集不用于选参。
demo.py 使用 template.txt 生成浏览器版。D2B_RA.pptx 是报告，build.mjs 记录幻灯片内容和排版，重建演示需要额外的 @oai/artifact-tool、slides 和 out 目录，训练及测试不依赖它。SHA256SUMS 供核对原始交付文件，重训后哈希可能变化。
