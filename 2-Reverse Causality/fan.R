
library(TwoSampleMR) # 加载 R 包
library(dplyr)
library(stringr)
getOption("timeout")
options(timeout = 10000)
# 1.准备数据 ---------------------------------------------------------------
# https://www.mrbase.org/
## 通过API一次获取所有trait
all <- available_outcomes(access_token = NULL)
str(all)

## 提取暴露表型id示例，多肉眼看看
# ami<-read.csv("0-GWAS dataset-ALL-sample-Disease-type.csv")
# # expose_query <- all %>%
#   dplyr::filter(population == "European") %>%
#   dplyr::filter(grepl(paste(c("ebi-a-GCST010118","bbj-a-77","ieu-a-1090","ieu-a-23","finn-b-E4_DM2","finn-b-T2D","finn-b-T1D"), collapse = "|"), id, ignore.case = TRUE))
expose_query<-read.csv("outcome.csv")
## 提取工具变量SNP-暴露因素
instruments <- extract_instruments(
  outcomes = expose_query$id, # 暴露因素
  p1 = 1e-5, # 关联性假设
  clump = TRUE, # 去除强连锁不平衡的SNP，确保独立性
  kb = 10000, # 连锁不平衡区域长度
  r2 = 0.001, # 连锁不平衡小于 0.001
  access_token = NULL
)
a <- data.frame(id.exposure=expose_query$id,expose_query$trait)
b <- left_join(instruments,a,by="id.exposure")
instruments <- b
instruments$exposure <- instruments$expose_query.trait
instruments <- select(instruments,-expose_query.trait)

out <-read.csv("wxpo.csv")
## 提取暴露因素-结局变量的GWAS数据
outcome_dat <- extract_outcome_data(
  snps = instruments$SNP, # SNP ID
  outcomes = out$id, # MR base中的疾病ID
  proxies = FALSE, # 找不到 SNP 时不使用代理 SNP, 默认值是 TRUE
  maf_threshold = 0.01, # 最小等位基因频率, 默认值是 0.3, 大样本 GWAS 可以适当调低
  access_token = NULL
)

## 预处理-使其效应等位与效应量一致
mydata <- harmonise_data(
  exposure_dat = instruments,
  outcome_dat = outcome_dat,
  action = 3 # 1-3 越严格，默认为2
)
# mydata <- mydata %>% filter(mr_keep=="TRUE")#保留参与MR分析的snp
# 2.MR分析 ---------------------------------------------------------------

## 查看可选方法
subset(mr_method_list(), use_by_default)$obj

res <- mr(mydata) # 同时使用所有方法
mr_scatter_plot(res, mydata) # 主要看IVW
res_ivw <- res %>%
  filter(method == "Inverse variance weighted") %>%
  mutate(exp = str_remove(exposure, " [|].+"))
## 校正p值,挑选显著结果
res_ivw$p.adjust <- p.adjust(res_ivw$pval, method = "BH")
# res_ivw_sig <- res_ivw %>%
#   filter(p.adjust < 0.05)
res_ivw_sig <- res_ivw %>%
  filter(pval < 0.05)
## 筛完后再做所有方法的MR
mydata_filter <- mydata %>% filter(id.exposure %in% res_ivw_sig$id.exposure)
res <- mr(mydata_filter) # 同时使用所有方法
mr_scatter_plot <- mr_scatter_plot(res, mydata_filter) # 主要看IVW

## 结局是2分类时用log(or) 代替 beta效应量
or <- generate_odds_ratios(res)
## 森林图-数据准备
res_ivw <- generate_odds_ratios(res) %>%
  # filter(id.exposure %in% res_ivw_sig$id.exposure) %>%
  mutate(
    exp = str_remove(exposure, " [|].+"),
    outcome = str_remove(outcome, " [|].+"),
    b_2 = sprintf("%0.2f", b),
    se_2 = sprintf("%0.2f", se),
    pval_2 = sprintf("%0.3f", pval),
    OR95CI = str_c(
      sprintf("%0.2f", or),
      " (", sprintf("%0.2f", or_lci95), ", ",
      sprintf("%0.2f", or_uci95), ")"
    )
  ) %>%
  arrange(exp, method)
fwrite(
  res_ivw[, c("exp", "outcome","method", "nsnp", "b_2", "se_2", "OR95CI", "pval_2")],
  "03-MR分析结果.txt"
)
## 森林图-绘图
res_ivw2 <- res_ivw[order(res_ivw$outcome), ]
library(forestplot)
# 设置绘图参数
plot_width <- 34 / 2.54
plot_height <- 16 / 2.54
# 绘制森林图并保存为 PDF
pdf(file = "04-森林图.pdf", width = plot_width, height = plot_height)
forestplot(
  res_ivw2,
  labeltext = c(exp, outcome,method, nsnp, b_2, se_2, OR95CI, pval_2),
  graph.pos = 5,
  mean = or,
  lower = or_lci95,
  upper = or_uci95,
  xlog = TRUE,
  cex = 1,
  lineheight = "auto",
  colgap = unit(8, "mm"),
  lwd.ci = 1,
  boxsize = 0.3
) %>%
  fp_add_lines(h_2 = gpar(lty = 2)) %>%
  fp_set_style(
    box = "#288DEF",
    line = "#667DDC",
    summary = "#288DEF",
    align = "lrrrrr",
    hrz_lines = "#999999"
  ) %>%
  fp_add_header(
    exp = c("Exposure"),
    outcome=c("Outcome"),
    method = c("Method"),
    nsnp = c("Number of SNPs"),
    b_2 = c("Beta"),
    se_2 = c("Standard error"),
    OR95CI = c("OR (95%CI)"),
    pval_2 = c("P value")
  ) %>%
  fp_set_zebra_style("#EFEFEF")
dev.off()
