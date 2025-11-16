#' DNA序列编码（五聚体转为因子矩阵）
#'
#' 将DNA五聚体字符串（如"GGACA"）拆分为单个碱基，转换为包含因子水平的矩阵，
#' 用于机器学习模型的输入特征处理。
#'
#' @param dna_strings 字符型向量，每个元素为长度为5的DNA序列（仅含A/T/C/G）
#' @return 数据框，包含5列（nt_pos1至nt_pos5），每列均为因子型（水平：A/T/C/G）
#' @keywords internal  # 声明为内部辅助函数，不向用户导出
#' @examplesIf FALSE
#' # 示例代码必须保证括号和引号成对出现
#' dna_encoding(c("GGACA", "ATCGT"))
dna_encoding <- function(dna_strings) {
  nn <- nchar(dna_strings[1])
  seq_m <- matrix(unlist(strsplit(dna_strings, "")), ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}

#' 批量样本的m6A位点预测
#'
#' 接收包含特征的数据框，使用训练好的随机森林模型预测每个样本的m6A概率和状态，
#' 返回添加预测结果的新数据框。
#'
#' @param ml_fit 训练好的随机森林模型对象（如rf_fit）
#' @param feature_df 输入数据框，必须包含列：gc_content、RNA_type、RNA_region、
#'   exon_length、distance_to_junction、evolutionary_conservation、DNA_5mer
#' @param positive_threshold 数值型（0-1），概率大于该值则判定为Positive（默认0.5）
#' @return 数据框，在输入feature_df基础上新增两列：
#'   predicted_m6A_prob（预测概率，保留3位小数）、
#'   predicted_m6A_status（预测状态：Positive/Negative）
#' @import randomForest
#' @export
#' @examples
#' # 加载示例数据和模型
#' rf_fit <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' example_data <- read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))
#' # 批量预测
#' prediction_multiple(rf_fit, example_data, positive_threshold = 0.6)
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5) {
  stopifnot(all(c("gc_content", "RNA_type", "RNA_region", "exon_length",
                  "distance_to_junction", "evolutionary_conservation", "DNA_5mer") %in% colnames(feature_df)))

  feature_df$RNA_type <- factor(feature_df$RNA_type,
                                levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  feature_df$RNA_region <- factor(feature_df$RNA_region,
                                  levels = c("CDS", "intron", "3'UTR", "5'UTR"))

  encoded_seq <- dna_encoding(feature_df$DNA_5mer)
  feature_df_encoded <- cbind(feature_df, encoded_seq)

  pred_prob <- predict(ml_fit, newdata = feature_df_encoded, type = "prob")[, "Positive"]
  feature_df$predicted_m6A_prob <- round(pred_prob, 3)
  feature_df$predicted_m6A_status <- ifelse(pred_prob > positive_threshold,
                                            "Positive", "Negative")

  return(feature_df)
}

#' 单个样本的m6A位点预测
#'
#' 接收单个样本的特征值，使用训练好的模型预测其m6A概率和状态，返回命名向量。
#'
#' @param ml_fit 训练好的随机森林模型对象（如rf_fit）
#' @param gc_content 数值型，GC含量（0-1）
#' @param RNA_type 字符型，RNA类型（mRNA/lincRNA/lncRNA/pseudogene）
#' @param RNA_region 字符型，RNA区域（CDS/intron/3'UTR/5'UTR）
#' @param exon_length 数值型，外显子长度
#' @param distance_to_junction 数值型，到连接点的距离
#' @param evolutionary_conservation 数值型，进化保守性（0-1）
#' @param DNA_5mer 字符型，5碱基DNA序列（如"GGACA"）
#' @param positive_threshold 数值型（0-1），判定Positive的阈值（默认0.5）
#' @return 命名向量，包含两个元素：
#'   predicted_m6A_prob（预测概率）、predicted_m6A_status（预测状态）
#' @export
#' @examples
#' rf_fit <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' prediction_single(rf_fit, gc_content = 0.5, RNA_type = "mRNA", RNA_region = "CDS",
#'                   exon_length = 10, distance_to_junction = 8, evolutionary_conservation = 0.5,
#'                   DNA_5mer = "GGACA", positive_threshold = 0.5)
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region, exon_length,
                              distance_to_junction, evolutionary_conservation, DNA_5mer,
                              positive_threshold = 0.5) {
  single_df <- data.frame(
    gc_content = gc_content,
    RNA_type = RNA_type,
    RNA_region = RNA_region,
    exon_length = exon_length,
    distance_to_junction = distance_to_junction,
    evolutionary_conservation = evolutionary_conservation,
    DNA_5mer = DNA_5mer,
    stringsAsFactors = FALSE
  )

  result_df <- prediction_multiple(ml_fit, single_df, positive_threshold)

  returned_vector <- c(
    predicted_m6A_prob = as.character(result_df$predicted_m6A_prob),
    predicted_m6A_status = as.character(result_df$predicted_m6A_status)
  )

  return(returned_vector)
}
