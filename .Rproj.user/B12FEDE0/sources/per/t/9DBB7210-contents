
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
expose_query <- all %>%
  dplyr::filter(grepl(paste(c("ebi-a-GCST010118","bbj-a-77","ieu-a-1090","ieu-a-23","finn-b-E4_DM2","finn-b-T2D","finn-b-T1D"), collapse = "|"), id, ignore.case = TRUE))
# expose_query<-read.csv("wxpo.csv")
## 提取工具变量SNP-暴露因素 -----
instruments <- extract_instruments(
  outcomes = c("finn-b-E4_DM2","finn-b-E4_DM1"), # 暴露因素
  p1 = 5e-8, # 关联性假设
  clump = TRUE, # 去除强连锁不平衡的SNP，确保独立性
  kb = 10000, # 连锁不平衡区域长度
  r2 = 0.001
  , # 连锁不平衡小于 0.001
  access_token = NULL
)


## 提取暴露因素-结局变量的GWAS数据 -----
outcome_dat <- extract_outcome_data(
  snps = instruments$SNP, # SNP ID
  outcomes ="ukb-b-8329", # MR base中的疾病ID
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

## 绘制散点图
if(dir.exists("output/mr_scatter_plot")!=TRUE){
  dir.create("output/mr_scatter_plot")
}
for(i in 1:length(mr_scatter_plot)){
  exposure_name <- unique(mr_scatter_plot[[i]]$data$id.exposure)
  outcome_name <- unique(mr_scatter_plot[[i]]$data$id.outcome)
  ggsave(paste0("output/mr_scatter_plot/mr_scatter_plot-",str_remove(exposure_name, " +.[|]"),"-",str_remove(outcome_name, " [|].+"),".pdf"),
         plot = mr_scatter_plot[[i]],width = 5,height = 5)
}
## 结局是2分类时用log(or) 代替 beta效应量
or <- generate_odds_ratios(res)
## 森林图-数据准备
res_ivw <- generate_odds_ratios(res) %>%
  filter(id.exposure %in% res_ivw_sig$id.exposure) %>%
  mutate(
    exp = str_remove(exposure, " [|].+"),
    b_2 = sprintf("%0.4f", b),
    se_2 = sprintf("%0.2f", se),
    pval_2 = sprintf("%0.4f", pval),
    OR95CI = str_c(
      sprintf("%0.3f", or),
      " (", sprintf("%0.3f", or_lci95), ", ",
      sprintf("%0.3f", or_uci95), ")"
    )
  ) %>%
  arrange(exp, method)
fwrite(
  res_ivw[, c("exp", "method", "nsnp", "b_2", "se_2", "OR95CI", "pval_2")],
  "03-MR分析结果.txt"
)
res_ivw2 <- res_ivw[order(res_ivw$exposure), ]
## 森林图-绘图
library(forestplot)
# 设置绘图参数
plot_width <- 34 / 2.54
plot_height <- 16 / 2.54
# 绘制森林图并保存为 PDF
pdf(file = "04-森林图.pdf", width = plot_width, height = plot_height)
forestplot(
  res_ivw2,
  labeltext = c(exposure, method, nsnp, b_2, se_2, OR95CI, pval_2),
  graph.pos = 5,
  mean = or,
  lower = or_lci95,
  upper = or_uci95,
  xlog = TRUE,
  cex = 1,
  lineheight = "auto",
  colgap = unit(8, "mm"),
  lwd.ci = 1,
  boxsize = 0.2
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
    exposure = c("Exposure"),
    method = c("Method"),
    nsnp = c("Number of SNPs"),
    b_2 = c("Beta"),
    se_2 = c("Standard error"),
    OR95CI = c("OR (95%CI)"),
    pval_2 = c("P value")
  ) %>%
  fp_set_zebra_style("#EFEFEF")
dev.off()


# 3.结果评价 ---------------------------------------------------------------
## 调和数据
dat=mydata_filter
mydata_filter$samplesize.exposure<-189113
# dat$samplesize.exposure <- 114999
dat$EAF2 <- (1 - dat$eaf.exposure)
dat$MAF <- pmin(dat$eaf.exposure, dat$EAF2)
PVEfx <- function(BETA, MAF, SE, N){
  pve <- (2*(BETA^2)*MAF*(1 - MAF))/((2*(BETA^2)*MAF*(1 - MAF)) + ((SE^2)*2*N*MAF*(1 - MAF)))
  return(pve)
}
dat$PVE <- mapply(PVEfx, dat$beta.exposure, dat$MAF, dat$se.exposure, N = dat$samplesize.exposure)
dat$FSTAT <- ((dat$samplesize.exposure - 1 - 1)/1)*(dat$PVE/(1 - dat$PVE))
unique((dat$exposure2))
unique((dat$FSTAT<10))
write.csv(dat,"output/1.dat.csv", row.names = F)##输出后要手动整理表格，可以代码整理

dat$exposure2 <- gsub("\\|\\|.*$", "", dat$exposure)# 删除样本名列中的"||"后的字符
result <- aggregate(FSTAT ~ exposure2, data = dat, FUN = function(x) c(count = length(x),median = median(x), max = max(x), min = min(x)))# 计算中值、最大值、最小值
result_list<-cbind(result$exposure2,as.data.frame(result$FSTAT))
colnames(result_list) <- c("Exposure", "Number of SNPs", "Median of F", "Minimum of F", "Maximum of F")
write.csv(result_list,"output/2.dat-exposure.csv", row.names = F)
## 异质性检验
het <- mr_heterogeneity(mydata_filter) # 0假设：无异质性
het
fwrite(het,"output/het.csv")
het_filter <- het %>% filter(Q_pval<0.05,method=="Inverse variance weighted")
if(nrow(het_filter)==0){
  print("IVW不存在异质性")
}else{
  print("IVW存在异质性,该暴露-结局需要做随机效应模型")
  het_filter
}
### 存在异质性：1.剔除outcome中p值小的SNP  2.随机效应模型
# mr_mre <- mr(mydata_filter, method_list = c("mr_ivw_mre"))
# fwrite(mr_mre,"output/mr_mre.csv")
mr_scatter_plot<-mr_scatter_plot(res, mydata_filter)
## 绘制散点图
if(dir.exists("output/mr_scatter_plot_mre")!=TRUE){
  dir.create("output/mr_scatter_plot_mre")
}
for(i in 1:length(mr_scatter_plot)){
  exposure_name <- unique(mr_scatter_plot[[i]]$data$id.exposure)
  outcome_name <- unique(mr_scatter_plot[[i]]$data$id.outcome)
  ggsave(paste0("output/mr_scatter_plot_mre/mr_scatter_plot-",str_remove(exposure_name, " +.[|]"),"-",str_remove(outcome_name, " [|].+"),".pdf"),
         plot = mr_scatter_plot[[i]],width = 5,height = 5)
}
## 水平多效性检验：一个突变影响多个表型
mr_pleiotropy_test<-mr_pleiotropy_test(mydata_filter) # 也就是看混杂因素是否存在
fwrite(mr_pleiotropy_test,"output/mr_pleiotropy_test.csv")
mr_pleiotropy_test_filter <- mr_pleiotropy_test %>% filter(pval<0.05)
if(nrow(mr_pleiotropy_test_filter)==0){
  print("不存在混杂因素")
}else{
  print("存在混杂因素,需要把不合格的提取出来做presso多效性,
        根据结果考虑剔除snp或者剔除暴露,或者用egger")
  mr_pleiotropy_test_filter
}

### presso多效性，可显示异常snp
# mr_presso <- run_mr_presso(mydata_filter, NbDistribution = 3000)

## Leave-one-out
loo <- mr_leaveoneout(mydata_filter)
fwrite(loo,"output/Leave-one-out.csv")
mr_leaveoneout_plot <- mr_leaveoneout_plot(loo) 
if(dir.exists("output/mr_leaveoneout_plot2")!=TRUE){
  dir.create("output/mr_leaveoneout_plot2")
}
for(i in 1:length(mr_leaveoneout_plot)){
  exposure_name <- unique(mr_leaveoneout_plot[[i]]$data$id.exposure)
  outcome_name <- unique(mr_leaveoneout_plot[[i]]$data$id.outcome)
  ggsave(paste0("output/mr_leaveoneout_plot2/mr_leaveoneout_plot-",str_remove(exposure_name, " +.[|]"),"-",str_remove(outcome_name, " [|].+"),".pdf"),
         plot = mr_leaveoneout_plot[[i]],width = 5,height = 5)
}

## 3.4.方向检验----
# 需要harmonise后的数据
# mydata_filter$samplesize.outcome<-212453
mydata_filter_r <- mydata_filter
# 通过暴露、结局的p值和样本量计算暴露、结局的相关性
# mydata_filter_2$samplesize.exposure <- 114999

mydata_filter_r$r.exposure <- get_r_from_pn(mydata_filter$pval.exposure,
                                            mydata_filter$samplesize.exposure)
mydata_filter_r$r.outcome <- get_r_from_pn(mydata_filter$pval.outcome,
                                           mydata_filter$samplesize.outcome)
# directionality_test方向检验，内核是mr_steiger()
mr_directionality_test <- directionality_test(mydata_filter_r)
mr_directionality_test #correct_causal_direction列为TRUE表示方向正确
fwrite(mr_directionality_test,"output/mr_directionality_test.csv")
# 可视化 ---------------------------------------------------------------

## 散点图
# mr_mre_2 <- mr(mydata_filter_2, method_list = c("mr_ivw_mre","mr_wald_ratio","mr_egger_regression","mr_weighted_median","mr_ivw","mr_simple_mode","mr_weighted_mode"))
# mr_scatter_plot<-mr_scatter_plot(mr_mre_2, mydata_filter_2)
# ## 绘制散点图
# if(dir.exists("output/mr_scatter_plot_mre2")!=TRUE){
#   dir.create("output/mr_scatter_plot_mre2")
# }
# for(i in 1:length(mr_scatter_plot)){
#   exposure_name <- unique(mr_scatter_plot[[i]]$data$exposure)
#   outcome_name <- unique(mr_scatter_plot[[i]]$data$outcome)
#   ggsave(paste0("output/mr_scatter_plot_mre2/mr_scatter_plot-",exposure_name,"-",outcome_name,".pdf"),
#          plot = mr_scatter_plot[[i]],width = 5,height = 5)
# }
# 
# 
# 
# ## 4.1.森林图----
# res_ivw <- generate_odds_ratios(mr_mre_2) %>%
#   mutate(
#     exp = str_remove(exposure, " [|].+"),
#     b_2 = sprintf("%0.2f", b),
#     se_2 = sprintf("%0.2f", se),
#     pval_2 = sprintf("%0.3f", pval),
#     OR95CI = str_c(
#       sprintf("%0.2f", or),
#       " (", sprintf("%0.2f", or_lci95), ", ",
#       sprintf("%0.2f", or_uci95), ")"
#     )
#   ) %>%
#   arrange(exp, method)
# fwrite(
#   res_ivw[, c("exp", "method", "nsnp", "b_2", "se_2", "OR95CI", "pval_2")],
#   "05-MR分析结果.txt"
# )
# ## 森林图-绘图
# library(forestplot)
# # 设置绘图参数
# plot_width <- 34 / 2.54
# plot_height <- 16 / 2.54
# # 绘制森林图并保存为 PDF
# pdf(file = "06-森林图.pdf", width = plot_width, height = plot_height)
# forestplot(
#   res_ivw,
#   labeltext = c(exp, method, nsnp, b_2, se_2, OR95CI, pval_2),
#   graph.pos = 5,
#   mean = or,
#   lower = or_lci95,
#   upper = or_uci95,
#   xlog = TRUE,
#   cex = 1,
#   lineheight = "auto",
#   colgap = unit(8, "mm"),
#   lwd.ci = 1,
#   boxsize = 0.3
# ) %>%
#   fp_add_lines(h_2 = gpar(lty = 2)) %>%
#   fp_set_style(
#     box = "#288DEF",
#     line = "#667DDC",
#     summary = "#288DEF",
#     align = "lrrrrr",
#     hrz_lines = "#999999"
#   ) %>%
#   fp_add_header(
#     exp = c("Exposure"),
#     method = c("Method"),
#     nsnp = c("Number of SNPs"),
#     b_2 = c("Beta"),
#     se_2 = c("Standard error"),
#     OR95CI = c("OR (95%CI)"),
#     pval_2 = c("P value")
#   ) %>%
#   fp_set_zebra_style("#EFEFEF")
# dev.off()
# 

## 4.2.漏斗图----
res_single <- mr_singlesnp(mydata_filter)
mr_funnel_plot <- mr_funnel_plot(res_single) # 看IVW线两边是否对称
if(dir.exists("output/mr_funnel_plot")!=TRUE){
  dir.create("output/mr_funnel_plot")
}
for(i in 1:length(mr_funnel_plot)){
  exposure_name <- unique(mr_funnel_plot[[i]]$data$id.exposure)
  outcome_name <- unique(mr_funnel_plot[[i]]$data$id.outcome)
  ggsave(paste0("output/mr_funnel_plot/mr_funnel_plot-",str_remove(exposure_name, " +.[|]"),"-",str_remove(outcome_name, " [|].+"),".pdf"),
         plot = mr_funnel_plot[[i]],width = 5,height = 5)
}


# # 补充 ---------------------------------------
# forest_plot(res) # 多次暴露和多种结果的森林图

## 5.2.密度图----
mr_density_plot <- mr_density_plot(res_single,
                                   res,
                                   exponentiate = FALSE,
                                   bandwidth = "nrd0")
if(dir.exists("output/mr_density_plot")!=TRUE){
  dir.create("output/mr_density_plot")
}
for(i in 1:length(mr_density_plot)){
  exposure_name <- unique(mr_density_plot[[i]]$data$id.exposure)
  outcome_name <- unique(mr_density_plot[[i]]$data$id.outcome)
  ggsave(paste0("output/mr_density_plot/mr_density_plot-",str_remove(exposure_name, " +.[|]"),"-",str_remove(outcome_name, " [|].+"),".pdf"),
         plot = mr_density_plot[[i]],width = 5,height = 5)
}

## 5.3.径向图----
mydata_filter2<-mydata_filter[mydata_filter$mr_keep!="FALSE",]
library(RadialMR)
rad <- dat_to_RadialMR(mydata_filter2)
if(dir.exists("output/mr_radial_plot")!=TRUE){
  dir.create("output/mr_radial_plot")
}
for(i in 1:length(rad)){
  err <- try(ivw_radial(rad[[i]], 0.05, 1, 0.0001, TRUE))
  if("try-error" %in% class(err)){
    next
  }
  rad_res <- ivw_radial(rad[[i]], 0.05, 1, 0.0001, TRUE)
  name <- names(rad)[i]
  ggsave(paste0("output/mr_radial_plot/mr_radial_plot-",".pdf"),
         plot = plot_radial(rad_res),width = 5,height = 5)
  rad_res_2 <- egger_radial(rad[[i]], 0.05,1, TRUE)
  name <- names(rad)[i]
  ggsave(paste0("output/mr_radial_plot/mr_radial_plot-egger",".pdf"),
         plot = plot_radial(rad_res_2),width = 5,height = 5)  

}

