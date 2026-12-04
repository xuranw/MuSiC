#!/usr/bin/env Rscript
# test_endtoend.R — 用 MuSiC 自带的真实人胰岛数据跑完整 music_prop 流程
# 数据：EMTAB 单细胞 (1097 cells × 25453 genes) + GSE50244 bulk (89 samples)
# 预期：修复后不崩、比例全非负、和=1、方差有限

library(nnls)
library(MASS)
library(Matrix)
library(Biobase)
library(SingleCellExperiment)

# 加载 MuSiC 源码（不装包，直接 source）
src_dir <- "R"
source(file.path(src_dir, "analysis.R"))
source(file.path(src_dir, "construct.R"))
source(file.path(src_dir, "utils.R"))
source(file.path(src_dir, "music2.R"))
source(file.path(src_dir, "plot.R"))
source(file.path(src_dir, "simulation.R"))

cat("====== 加载真实数据 ======\n")
emtab <- readRDS("vignettes/data/EMTABesethealthy.rds")
gse   <- readRDS("vignettes/data/GSE50244bulkeset.rds")
cat("单细胞 ExpressionSet:", nrow(exprs(emtab)), "genes ×", ncol(exprs(emtab)), "cells\n")
cat("bulk ExpressionSet:", nrow(exprs(gse)), "genes ×", ncol(gse), "samples\n")
cat("细胞类型:", paste(pData(emtab)$cellType |> unique() |> head(10), collapse=", "), "...\n")

# ExpressionSet → SingleCellExperiment
sc.sce <- SingleCellExperiment(
  assays = list(counts = exprs(emtab)),
  colData = as(pData(emtab), "DataFrame")
)
cat("SCE 转换完成\n\n")

# bulk 矩阵
bulk.mtx <- exprs(gse)
cat("bulk.mtx:", dim(bulk.mtx), "\n\n")

cat("====== 跑 music_prop（6种细胞类型，ct.cov=TRUE 走 music.basic.ct 路径）======\n")
ct_select <- c("alpha", "beta", "delta", "gamma", "acinar", "ductal")

t0 <- proc.time()["elapsed"]
result <- tryCatch(
  withCallingHandlers(
    music_prop(bulk.mtx = bulk.mtx, sc.sce = sc.sce,
               clusters = "cellType", samples = "sampleID",
               select.ct = ct_select, ct.cov = TRUE,
               iter.max = 1000, nu = 0.0001, eps = 0.01),
    warning = function(w) {
      cat("  WARNING:", conditionMessage(w), "\n")
      invokeRestart("muffleWarning")
    }
  ),
  error = function(e) {
    cat("  ❌ CRASH:", conditionMessage(e), "\n")
    NULL
  }
)
elapsed <- proc.time()["elapsed"] - t0

if (is.null(result)) {
  cat("\n端到端测试失败：music_prop 崩溃。需要进一步调试。\n")
  quit(status = 1)
}

cat("\n====== 验证输出 ======\n")
prop <- result$Est.prop.weighted  # 89 samples × 6 cell types
cat("输出维度:", dim(prop), "\n")
cat("耗时:", sprintf("%.1f", elapsed), "秒\n")

# 检查 1：全非负
neg_count <- sum(prop < -1e-10)
cat("\n[检查1] 负值数量:", neg_count, "→", if(neg_count==0) "PASS" else "FAIL", "\n")

# 检查 2：每样本和≈1
row_sums <- rowSums(prop)
cat("[检查2] 每样本比例之和: min=", sprintf("%.6f", min(row_sums)),
    " max=", sprintf("%.6f", max(row_sums)), "→",
    if(max(abs(row_sums-1)) < 0.01) "PASS" else "FAIL", "\n")

# 检查 3：方差有限
if (!is.null(result$Var.prop)) {
  vp <- unlist(result$Var.prop)
  cat("[检查3] 方差全部有限:", all(is.finite(vp)), "→",
      if(all(is.finite(vp))) "PASS" else "FAIL", "\n")
} else {
  cat("[检查3] Var.prop 未返回，跳过\n")
}

# 检查 4：R² 合理
if (!is.null(result$r.squared.full)) {
  rsq <- result$r.squared.full
  cat("[检查4] R²: min=", sprintf("%.3f", min(rsq, na.rm=T)),
      " max=", sprintf("%.3f", max(rsq, na.rm=T)), "\n")
}

# 打印前3样本的占比，让你看真实结果
cat("\n====== 前 3 个 bulk 样本的 6 类细胞占比 ======\n")
print(round(head(prop, 3), 4))

cat("\n====== 端到端验证完成 ======\n")
cat("原始 MuSiC 在 ct.cov=TRUE 路径中，weight.cal.ct 返回负数时整个流程崩溃。\n")
cat("修复后：负协方差被 pmax 兜底 → weight clip → ginv 回退 → 不崩。\n")
