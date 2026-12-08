#!/usr/bin/env Rscript
# B1 结果类别（接口第 6 节）：各数据集的 counts.json 都在、计数平衡时为 success，写 status/b1_status.json。
# 用法：b1_status.R --expr-datasets <tsv> --b1-dir <含各数据集子目录的目录> --out <json>
suppressPackageStartupMessages({ library(optparse); library(jsonlite) })
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(self)), "bulk_common.R"))
NODE <- "B1"
opt <- parse_args(OptionParser(option_list = list(make_option("--expr-datasets", dest = "datasets"), make_option("--versions"), make_option("--b1-dir", dest = "b1"), make_option("--out"))))
FLAGS <- c(datasets = "expr-datasets", b1 = "b1-dir", out = "out")
for (k in names(FLAGS)) if (is.null(opt[[k]])) bulk_fail(NODE, "缺少参数 --%s", FLAGS[[k]])
# 接口 0.2.19 第 6 节：给了 --versions 时，在开始分析之前写本进程实际附加的包与 R 的版本（VERSIONS 进程汇总）
write_versions(opt$versions, "B1_STATUS")
ds <- read_tsv_strict(opt$datasets, NODE, "dataset_id")$dataset_id
per <- list()
for (d in ds) {
  f <- file.path(opt$b1, d, "counts.json")
  for (g in c(f, file.path(opt$b1, d, "expr.tsv"), file.path(opt$b1, d, "samples.tsv")))
    if (!file.exists(g)) bulk_fail(NODE, "缺少 %s", g)
  c <- fromJSON(f)
  parts <- c$n_unmapped + c$n_multimapped + c$n_missing_value + c$n_collapsed + c$n_kept
  if (parts != c$n_features_read) bulk_fail(NODE, "%s 的特征计数不平衡", d)
  # 接口 0.2.18 第 3.10 节第 1 条：同一受试者的重复样本设为不纳入的份数单列（0.2.17 及以前的 B1 输出没有这一项，按 0 计）
  n_dup <- if (is.null(c$n_excluded_same_subject)) 0L else c$n_excluded_same_subject
  per[[d]] <- list(n_features_read = c$n_features_read, n_kept = c$n_kept, platform_kind = c$platform_kind, n_excluded_same_subject = n_dup)
}
n_dup_all <- sum(vapply(per, function(x) as.numeric(x$n_excluded_same_subject), 0))
dup_note <- if (n_dup_all > 0) sprintf("；同一受试者的重复样本不纳入 %d 份（%s）", as.integer(n_dup_all),
                                       paste(sprintf("%s %d", names(per), vapply(per, function(x) as.integer(x$n_excluded_same_subject), 0L))[
                                         vapply(per, function(x) x$n_excluded_same_subject > 0, TRUE)], collapse = "，")) else ""
write_json_atomic(list(type = "module_status", node = "B1", result = "success",
                       reason = paste0(sprintf("读入并统一 %d 个数据集", length(ds)), dup_note), datasets = per), opt$out)
