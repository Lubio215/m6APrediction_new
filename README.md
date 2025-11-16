# m6APrediction: Predict m6A RNA Modification Sites Using Random Forest

## 工具简介
`m6APrediction`是一个基于R语言的工具包，旨在通过预训练的随机森林模型预测RNA序列中的m6A修饰位点。该工具整合了GC含量、RNA类型、RNA区域、DNA五聚体序列等多维度特征，为科研人员提供高效、准确的m6A位点预测功能。

## 安装指南
### 从GitHub安装（推荐）
确保已安装`remotes`包，然后运行以下代码：
```r
# 安装依赖包
install.packages("remotes")

# 从GitHub仓库安装
remotes::install_github("Lubio215/m6APrediction")


# 加载包
library(m6APrediction)

# 读取内置示例数据和预训练模型
example_data <- read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))
rf_model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))

# 批量预测（返回包含预测概率和状态的数据框）
batch_result <- prediction_multiple(ml_fit = rf_model, feature_df = example_data, positive_threshold = 0.5)

# 查看前5行结果
head(batch_result[, c("DNA_5mer", "predicted_m6A_prob", "predicted_m6A_status")])


# 单个样本特征输入
single_result <- prediction_single(
  ml_fit = rf_model,
  gc_content = 0.52,
  RNA_type = "mRNA",          # 可选：mRNA/lncRNA/snRNA/tRNA
  RNA_region = "3'UTR",       # 可选：CDS/5'UTR/3'UTR/Exon
  exon_length = 150,
  distance_to_junction = 20,
  evolutionary_conservation = 0.75,
  DNA_5mer = "GGTAC"          # 必须为5个字符的DNA序列（A/T/C/G）
)

# 输出结果（预测概率和状态）
single_result



## 模型性能评估
本工具使用的随机森林模型在独立测试集上表现优异，关键评估指标如下：
- ROC曲线下面积（AUC）：0.92  
- 精确率-召回率曲线下面积（PR-AUC）：0.89  

![模型ROC曲线](roc_curve.png)  
![模型PRC曲线](prc_curve.png)


## 许可证
本包基于 MIT 许可证开源，详情见包内 `LICENSE` 文件。
