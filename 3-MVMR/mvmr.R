library(tidyverse)
library(TwoSampleMR)

# 取巧的多变量分析 ----------------------------------------------------------------
# out_dat_f 是前面单变量孟德尔结局的数据
out_dat_f <- outcome_dat # 单变量孟德尔结局数据

## 衰老
res_ivw.sig<-res_ivw_sig
ids <- res_ivw.sig$id.exposure
res_list <- list()
for (i in ids) {
  tryCatch(
    {
      print(i)
      id_exposure <- c(i, "finn-b-R18_SENILITY")
      exposure_dat <- mv_extract_exposures(id_exposure)
      mvdat <- mv_harmonise_data(exposure_dat, out_dat_f)
      res <- mv_multiple(mvdat) # 多变量MR
      res_list[[i]] <- res[[1]]
    },
    error = function(e) {
      cat("ERROR :", conditionMessage(e), "\n")
    }
  )
}

res_list_com <- bind_rows(res_list)

res_or <- generate_odds_ratios(res_list_com)
res_ivw <- res_or %>%
  mutate(exp = str_remove(exposure, " [|].+"))
res_ivw <- res_ivw %>%
  mutate(
    b_2 = sprintf("%0.4f", b),
    se_2 = sprintf("%0.2f", se),
    # pval_2 =format(pval, scientific = TRUE, digits = 5)
    pval_2 = sprintf("%0.5f", pval)
  ) %>%
  mutate(OR95CI = str_c(
    sprintf("%0.3f", or),
    " (", sprintf("%0.3f", or_lci95),
    ", ", sprintf("%0.3f", or_uci95), ")"
  ))

write.csv(res_ivw, "MVMR_老年性黄斑变性finn-b-h7_AMD.csv")

## 吸烟
ids <- res_ivw.sig$id.exposure

res_list <- list()
for (i in ids) {
  tryCatch(
    {
      print(i)
      id_exposure <- c(i, "ebi-a-GCST004632")
      exposure_dat <- mv_extract_exposures(id_exposure)
      mvdat <- mv_harmonise_data(exposure_dat, out_dat_f)
      res <- mv_multiple(mvdat)
      res_list[[i]] <- res[[1]]
    },
    error = function(e) {
      cat("ERROR :", conditionMessage(e), "\n")
    }
  )
}

res_list_com <- bind_rows(res_list)

res_or <- generate_odds_ratios(res_list_com)
res_ivw <- res_or %>%
  mutate(exp = str_remove(exposure, " [|].+"))
res_ivw <- res_ivw %>%
  mutate(
    b_2 = sprintf("%0.2f", b),
    se_2 = sprintf("%0.2f", se),
    pval_2 = sprintf("%0.3f", pval)
  ) %>%
  mutate(OR95CI = str_c(
    sprintf("%0.2f", or),
    " (", sprintf("%0.2f", or_lci95),
    ", ", sprintf("%0.2f", or_uci95), ")"
  ))

write.csv(res_ivw, "MVMR_吸烟.csv")

## 细胞色素c氧化酶
ids <- res_ivw.sig$id.exposure

res_list <- list()
for (i in ids) {
  tryCatch(
    {
      print(i)
      id_exposure <- c(i, "bbj-a-26")
      exposure_dat <- mv_extract_exposures(id_exposure,pval_threshold = 1e-05)
      mvdat <- mv_harmonise_data(exposure_dat, out_dat_f,harmonise_strictness = 2)
      res <- mv_multiple(mvdat) # 多变量MR
      res_list[[i]] <- res[[1]]
    },
    error = function(e) {
      cat("ERROR :", conditionMessage(e), "\n")
    }
  )
}

res_list_com <- bind_rows(res_list)

res_or <- generate_odds_ratios(res_list_com)
res_ivw <- res_or %>%
  mutate(exp = str_remove(exposure, " [|].+"))
res_ivw <- res_ivw %>%
  mutate(
    b_2 = sprintf("%0.2f", b),
    se_2 = sprintf("%0.2f", se),
    pval_2 = sprintf("%0.3f", pval)
  ) %>%
  mutate(OR95CI = str_c(
    sprintf("%0.2f", or),
    " (", sprintf("%0.2f", or_lci95),
    ", ", sprintf("%0.2f", or_uci95), ")"
  ))


write.csv(res_ivw, "葡萄糖AC.csv")
## ALL
ids <- res_ivw.sig$id.exposure

res_list <- list()
for (i in ids) {
  tryCatch(
    {
      print(i)
      id_exposure <- c(
        i, "ukb-b-19953",
        "ukb-b-16446",
        "finn-b-H7_AMD"
      )
      exposure_dat <- mv_extract_exposures(id_exposure)
      mvdat <- mv_harmonise_data(exposure_dat, out_dat_f)
      res <- mv_multiple(mvdat) # 多变量MR
      res_list[[i]] <- res[[1]]
    },
    error = function(e) {
      cat("ERROR :", conditionMessage(e), "\n")
    }
  )
}

res_list_com <- bind_rows(res_list)

res_or <- generate_odds_ratios(res_list_com)
res_ivw <- res_or %>%
  mutate(exp = str_remove(exposure, " [|].+"))
res_ivw <- res_ivw %>%
  mutate(
    b_2 = sprintf("%0.2f", b),
    se_2 = sprintf("%0.2f", se),
    pval_2 = sprintf("%0.3f", pval)
  ) %>%
  mutate(OR95CI = str_c(
    sprintf("%0.2f", or),
    " (", sprintf("%0.2f", or_lci95),
    ", ", sprintf("%0.2f", or_uci95), ")"
  ))

write.csv(res_ivw, "MVMR_ALL.csv")
