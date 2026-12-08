#!/usr/bin/env Rscript
# B4 标定（接口规格 INTERFACE.md 0.2.14 第 4 节）：失用签名分数 d_raw 与体能指标的 Spearman 相关及自助法区间。
# 用法：b4_calibrate.R --b1-root <目录> --signature <b2 signature.tsv> --exclusion <tsv> --measures <tsv> --calib-groups <tsv>
#        --seed-boot <int> [--signature-version excl] [--coverage-min 0.8] [--n-boot 2000] --outdir <目录>
# 输出：<outdir>/b4/calibration.tsv，<outdir>/status/b4_status.json
# 覆盖率不足的数据集不算，但照常消耗随机数（接口 3.9 第 11 条），其 rho、区间、n_void 写 NA，n、flip、primary、覆盖率照写（0.2.19）。
# 去掉 NA 后 n < 3 的指标：rho、区间、n_void 写 NA，自助法不做，随机数照第 11 条消耗；“常数”按精确判断（3.9 第 23 条）。
# 接口 0.2.18 第 4 节：n 按受试者计，自助法按受试者整群重抽（每人一份样本时与按样本重抽逐位相同）；同一受试者多份样本须在
# calib_groups 的 subject_aggregation 声明 subject_cluster，否则报错。
suppressPackageStartupMessages({ library(optparse); library(jsonlite); library(edgeR); library(singscore) })
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(self)), "bulk_common.R"))
NODE <- "B4"

opt <- parse_args(OptionParser(option_list = list(
  make_option("--b1-root", dest = "b1"), make_option("--signature"), make_option("--exclusion"), make_option("--measures"),
  make_option("--coverage-min", dest = "coverage_min", default = "0.8"),
  make_option("--calib-groups", dest = "groups"), make_option("--signature-version", dest = "sig_version", default = "excl"),
  make_option("--n-boot", dest = "n_boot", default = "2000"), make_option("--seed-boot", dest = "seed_boot"),
  make_option("--versions"), make_option("--outdir"))))
FLAGS <- c(b1 = "b1-root", signature = "signature", exclusion = "exclusion", measures = "measures", groups = "calib-groups",
           seed_boot = "seed-boot", outdir = "outdir")
for (k in names(FLAGS)) if (is.null(opt[[k]])) bulk_fail(NODE, "缺少参数 --%s", FLAGS[[k]])
# 接口 0.2.19 第 6 节：给了 --versions 时，在开始分析之前写本进程实际附加的包与 R 的版本（VERSIONS 进程汇总）
write_versions(opt$versions, "B4_CALIBRATE")
int_arg <- function(v, name, lo = -Inf) {
  x <- suppressWarnings(as.numeric(v))
  if (is.na(x) || !grepl("^-?[0-9]+$", v) || x < lo) bulk_fail(NODE, "%s 须为整数且不小于 %s：%s", name, lo, v)
  x
}
n_boot <- int_arg(opt$n_boot, "n_boot", 100); seed_boot <- int_arg(opt$seed_boot, "seed_boot")
coverage_min <- suppressWarnings(as.numeric(opt$coverage_min))
if (is.na(coverage_min) || coverage_min <= 0 || coverage_min > 1) bulk_fail(NODE, "coverage_min 须在 (0, 1] 内")
excl <- read_tsv_strict(opt$exclusion, NODE, "entrez")$entrez
if (!opt$sig_version %in% c("full", "excl")) bulk_fail(NODE, "signature_version 须为 full 或 excl")

sig <- read_tsv_strict(opt$signature, NODE, c("version", "direction", "entrez", "rank", "z_meta"))
sig <- sig[sig$version == opt$sig_version, ]
up_all <- sig$entrez[sig$direction == "up"]; dn_all <- sig$entrez[sig$direction == "down"]
# 3.9 第 27 条（与 B3 同口径）：签名为空时覆盖率记 0，数据集按覆盖率不足跳过（照常消耗随机数），全部跳过时 not_applicable
sig_empty <- !length(up_all) || !length(dn_all)
frac <- function(a, b) if (length(b)) length(a) / length(b) else 0
ms <- read_tsv_strict(opt$measures, NODE, c("dataset_id", "measure", "flip", "primary"))
if (anyDuplicated(paste(ms$dataset_id, ms$measure))) bulk_fail(NODE, "measures 有重复行")
ms$flip_l <- parse_bool(ms$flip, NODE, "measures.flip"); ms$primary_l <- parse_bool(ms$primary, NODE, "measures.primary")
if (any(!grepl("^m_", ms$measure))) bulk_fail(NODE, "measure 须为 samples 中 m_ 开头的列名")
grp <- read_tsv_strict(opt$groups, NODE, c("dataset_id", "group"))
if (!"subject_aggregation" %in% names(grp)) grp$subject_aggregation <- NA_character_  # 可选列，缺省为未声明（接口 0.2.18 第 4 节）
if (any(!is.na(grp$subject_aggregation) & grp$subject_aggregation != "subject_cluster"))
  bulk_fail(NODE, "calib_groups 的 subject_aggregation 只能为 NA 或 subject_cluster")
ms <- ms[radix_order(ms$dataset_id, ms$measure), ]

set.seed(seed_boot, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
consume_rng <- function(n) for (b in seq_len(n_boot)) if (n > 0) sample.int(n, n, replace = TRUE)  # 3.9 第 11、23 条
varies <- function(x) length(x) > 1 && any(x != x[1])  # 精确判断“不全相等”，与 B3 一致
res <- list(); cover <- list()
for (did in unique(ms$dataset_id)) {
  d <- file.path(opt$b1, "b1", did)
  if (!dir.exists(d)) bulk_fail(NODE, "measures 引用的数据集没有 B1 输出：%s", did)
  kind <- fromJSON(file.path(d, "counts.json"))$platform_kind
  ex <- read_tsv_strict(file.path(d, "expr.tsv"), NODE, "entrez")
  sm <- read_tsv_strict(file.path(d, "samples.tsv"), NODE, c("sample_id", "subject_id", "group", "tech_rep_of"))
  gl <- grp$group[grp$dataset_id == did]
  if (!length(gl)) bulk_fail(NODE, "calib_groups 没有数据集 %s", did)
  if (!all(gl %in% sm$group)) bulk_fail(NODE, "%s: calib_groups 引用了不存在的组别", did)
  agg <- unique(grp$subject_aggregation[grp$dataset_id == did])
  if (length(agg) != 1) bulk_fail(NODE, "%s: calib_groups 各行的 subject_aggregation 须相同", did)
  sm <- sm[is.na(sm$tech_rep_of) & sm$group %in% gl, ]
  sm <- sm[radix_order(sm$sample_id), ]
  # 接口 0.2.18 第 4 节：同一受试者多份样本只在声明 subject_cluster 时接受；声明了则每个样本都须有 subject_id
  subj <- sm$subject_id[!is.na(sm$subject_id)]
  if (is.na(agg) && anyDuplicated(subj))
    bulk_fail(NODE, "%s: 所选样本里同一 subject_id 出现多于一次（%s），没有声明 subject_aggregation=subject_cluster", did,
              paste(head(sort(unique(subj[duplicated(subj)]), method = "radix"), 5), collapse = ","))
  if (!is.na(agg) && any(is.na(sm$subject_id))) bulk_fail(NODE, "%s: 声明了 subject_cluster，但有所选样本没有 subject_id", did)
  unit <- ifelse(is.na(sm$subject_id), paste0("\r", sm$sample_id), sm$subject_id)  # 受试者号为 NA 的样本各自算一人
  mat <- suppressWarnings(matrix(as.numeric(as.matrix(ex[, sm$sample_id, drop = FALSE])), nrow = nrow(ex),
                                 dimnames = list(ex$entrez, sm$sample_id)))
  if (kind == "rnaseq_counts") {
    y <- DGEList(mat); keep <- filterByExpr(y)
    E <- cpm(calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM"), log = TRUE)
  } else if (kind == "rnaseq_normalized") {
    E <- mat[rowMeans(mat) >= 1, , drop = FALSE]
  } else E <- mat
  U <- rownames(E); R <- if (opt$sig_version == "excl") setdiff(U, excl) else U
  up <- intersect(up_all, R); dn <- intersect(dn_all, R)
  cu <- frac(up, up_all); cd <- frac(dn, dn_all)
  cover[[did]] <- list(cov_up = cu, cov_down = cd, n_samples = nrow(sm))
  if (cu < coverage_min || cd < coverage_min) {
    cover[[did]]$skipped <- "签名覆盖率低于 coverage_min"
    for (i in which(ms$dataset_id == did)) {
      m <- ms$measure[i]
      if (!m %in% names(sm)) bulk_fail(NODE, "%s: samples 没有指标列 %s", did, m)
      n <- length(unique(unit[!is.na(suppressWarnings(as.numeric(sm[[m]])))]))  # 受试者数
      consume_rng(n)  # 接口 3.9 第 11 条：照常消耗随机数
      res[[length(res) + 1]] <- data.frame(dataset_id = did, measure = m, n = fmt_int(n), flip = fmt_bool(ms$flip_l[i]),
        primary = fmt_bool(ms$primary_l[i]), cov_up = fmt_num(cu), cov_down = fmt_num(cd),
        rho = "NA", rho_lo = "NA", rho_hi = "NA", n_void = "NA", stringsAsFactors = FALSE)
    }
    next
  }
  D <- simpleScore(rankGenes(E[R, , drop = FALSE]), upSet = up, downSet = dn, centerScore = TRUE, knownDirection = TRUE)$TotalScore
  for (i in which(ms$dataset_id == did)) {
    m <- ms$measure[i]
    if (!m %in% names(sm)) bulk_fail(NODE, "%s: samples 没有指标列 %s", did, m)
    v <- suppressWarnings(as.numeric(sm[[m]]))
    ok <- !is.na(v)
    s <- if (ms$flip_l[i]) -v[ok] else v[ok]; dd <- D[ok]
    u <- unit[ok]; uu <- unique(u)   # 受试者按首个样本的 sample_id 字节序排列
    members <- split(seq_along(u), factor(u, levels = uu))
    n <- length(uu)
    if (n < 3) {
      consume_rng(n)
      res[[length(res) + 1]] <- data.frame(dataset_id = did, measure = m, n = fmt_int(n), flip = fmt_bool(ms$flip_l[i]),
        primary = fmt_bool(ms$primary_l[i]), cov_up = fmt_num(cu), cov_down = fmt_num(cd),
        rho = "NA", rho_lo = "NA", rho_hi = "NA", n_void = "NA", stringsAsFactors = FALSE)
      next
    }
    rho <- if (varies(s) && varies(dd)) cor(dd, s, method = "spearman") else NA_real_
    bs <- numeric(n_boot)
    for (b in seq_len(n_boot)) {
      ix <- unlist(members[sample.int(n, n, replace = TRUE)], use.names = FALSE)  # 整群重抽：抽中的受试者带上他的全部样本
      bs[b] <- if (varies(s[ix]) && varies(dd[ix])) cor(dd[ix], s[ix], method = "spearman") else NA_real_
    }
    vb <- bs[!is.na(bs)]
    res[[length(res) + 1]] <- data.frame(dataset_id = did, measure = m, n = fmt_int(n), flip = fmt_bool(ms$flip_l[i]),
                                         primary = fmt_bool(ms$primary_l[i]), cov_up = fmt_num(cu), cov_down = fmt_num(cd), rho = fmt_num(rho),
                                         rho_lo = fmt_num(if (length(vb)) unname(quantile(vb, 0.025, type = 7)) else NA),
                                         rho_hi = fmt_num(if (length(vb)) unname(quantile(vb, 0.975, type = 7)) else NA),
                                         n_void = fmt_int(sum(is.na(bs))), stringsAsFactors = FALSE)
  }
}
tab <- do.call(rbind, res)
write_tsv_chr(tab[radix_order(tab$dataset_id, tab$measure), ], file.path(opt$outdir, "b4", "calibration.tsv"))
n_ok <- sum(tab$rho != "NA")
write_json_atomic(list(type = "module_status", node = "B4", result = if (n_ok) "success" else "not_applicable",
                       reason = if (sig_empty) "上游签名为空" else sprintf("算出相关的指标 %d 个，共 %d 个", n_ok, nrow(tab)), signature_version = opt$sig_version,
                       coverage = cover), file.path(opt$outdir, "status", "b4_status.json"))
