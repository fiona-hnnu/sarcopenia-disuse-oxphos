#!/usr/bin/env Rscript
# B2 签名（接口规格 INTERFACE.md 0.2.12 第 2 节）：逐数据集 limma 差异 → 加权 Stouffer 合并 → 全版与剔除版签名。
# 用法：b2_signature.R --b1-root <含 b1/<id>/ 的目录> --contrasts <tsv> --exclusion <tsv> --signature-id <s>
#        --design paired|two_group [--n-genes 100] [--present-num 7 --present-den 10] [--agree-num 2 --agree-den 3]
#        [--single-q 0.05] --outdir <目录>
# 输出：<outdir>/b2/{per_dataset/<id>.tsv, meta.tsv, signature.tsv, summary.json}，<outdir>/status/b2_status.json
suppressPackageStartupMessages({ library(optparse); library(jsonlite); library(limma); library(edgeR) })
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(self)), "bulk_common.R"))
NODE <- "B2"

opt <- parse_args(OptionParser(option_list = list(
  make_option("--b1-root", dest = "b1"), make_option("--contrasts"), make_option("--exclusion"),
  make_option("--signature-id", dest = "sig"), make_option("--design"),
  make_option("--n-genes", dest = "n_genes", type = "character", default = "100"),
  make_option("--present-num", dest = "present_num", type = "character", default = "7"),
  make_option("--present-den", dest = "present_den", type = "character", default = "10"),
  make_option("--agree-num", dest = "agree_num", type = "character", default = "2"),
  make_option("--agree-den", dest = "agree_den", type = "character", default = "3"),
  make_option("--single-q", dest = "single_q", type = "character", default = "0.05"),
  make_option("--main-signature", dest = "main_sig", type = "character", default = "false"),
  make_option("--versions"), make_option("--outdir"))))
FLAGS <- c(b1 = "b1-root", contrasts = "contrasts", exclusion = "exclusion", sig = "signature-id", design = "design", outdir = "outdir")
for (k in names(FLAGS)) if (is.null(opt[[k]])) bulk_fail(NODE, "缺少参数 --%s", FLAGS[[k]])
# 接口 0.2.19 第 6 节：给了 --versions 时，在开始分析之前写本进程实际附加的包与 R 的版本（VERSIONS 进程汇总）
write_versions(opt$versions, "B2_SIGNATURE")
main_sig <- parse_bool(opt$main_sig, NODE, "main_signature")
num_arg <- function(v, name, lo = -Inf, hi = Inf, lo_open = FALSE, hi_open = FALSE, integer = FALSE) {
  x <- suppressWarnings(as.numeric(v))
  if (length(x) != 1 || is.na(x) || !is.finite(x)) bulk_fail(NODE, "%s 须为数值：%s", name, v)
  if (integer && x != floor(x)) bulk_fail(NODE, "%s 须为整数：%s", name, v)
  if ((lo_open && x <= lo) || (!lo_open && x < lo) || (hi_open && x >= hi) || (!hi_open && x > hi)) bulk_fail(NODE, "%s 超出范围：%s", name, v)
  x
}
n_genes <- num_arg(opt$n_genes, "n_genes", 10, 1000, integer = TRUE)
present_num <- num_arg(opt$present_num, "present_num", 1, integer = TRUE); present_den <- num_arg(opt$present_den, "present_den", 1, integer = TRUE)
agree_num <- num_arg(opt$agree_num, "agree_num", 1, integer = TRUE); agree_den <- num_arg(opt$agree_den, "agree_den", 1, integer = TRUE)
if (present_num > present_den || agree_num > agree_den) bulk_fail(NODE, "present_num、agree_num 须不大于各自的分母")
single_q <- num_arg(opt$single_q, "single_q", 0, 1, lo_open = TRUE, hi_open = TRUE)
if (!opt$design %in% c("paired", "two_group")) bulk_fail(NODE, "design 须为 paired 或 two_group")
if (!nzchar(opt$sig)) bulk_fail(NODE, "signature_id 不能为空")

# 接口 0.2.11：pairing、tissue 两列由契约与输入登记绑定、由输入解析程序按 main_signature 核对；本脚本只要求它们在表中
con <- read_tsv_strict(opt$contrasts, NODE, c("dataset_id", "level_ref", "level_test", "by", "arm_filter", "n_units", "pairing", "tissue"))
if (!nrow(con)) bulk_fail(NODE, "contrasts 没有数据行")
if (anyDuplicated(con$dataset_id)) bulk_fail(NODE, "contrasts 的 dataset_id 重复")
want_by <- if (opt$design == "paired") "timepoint" else "group"
if (any(con$by != want_by)) bulk_fail(NODE, "%s 设计的 by 须为 %s", opt$design, want_by)
if (any(con$level_ref == con$level_test)) bulk_fail(NODE, "level_ref 与 level_test 不能相同")
excl <- read_tsv_strict(opt$exclusion, NODE, "entrez")$entrez
if (any(is.na(excl)) || any(!grepl("^[0-9]+$", excl))) bulk_fail(NODE, "exclusion 的 entrez 须为整数")

per <- list(); summ <- list()
for (i in seq_len(nrow(con))) {
  cr <- con[i, ]; did <- cr$dataset_id
  d <- file.path(opt$b1, "b1", did)
  if (!dir.exists(d)) bulk_fail(NODE, "contrasts 引用的数据集没有 B1 输出：%s", did)
  kind <- fromJSON(file.path(d, "counts.json"))$platform_kind
  ex <- read_tsv_strict(file.path(d, "expr.tsv"), NODE, "entrez")
  sm <- read_tsv_strict(file.path(d, "samples.tsv"), NODE, c("sample_id", "subject_id", "group", "timepoint", "arm", "tech_rep_of"))
  sm <- sm[is.na(sm$tech_rep_of), ]
  if (!is.na(cr$arm_filter)) sm <- sm[!is.na(sm$arm) & sm$arm == cr$arm_filter, ]
  lev <- sm[[cr$by]]
  n_other <- sum(is.na(lev) | !lev %in% c(cr$level_ref, cr$level_test))
  sm <- sm[!is.na(lev) & lev %in% c(cr$level_ref, cr$level_test), ]
  n_unpaired <- 0L
  if (opt$design == "paired") {
    has <- !is.na(sm$subject_id)
    dupkey <- paste(sm$subject_id, sm[[cr$by]], sep = "\r")[has]
    if (anyDuplicated(dupkey)) bulk_fail(NODE, "%s: 同一受试者同一水平多于一个样本", did)
    sub <- sm$subject_id[has]
    ok_subj <- intersect(sub[sm[[cr$by]][has] == cr$level_ref], sub[sm[[cr$by]][has] == cr$level_test])
    keep <- has & sm$subject_id %in% ok_subj
    n_unpaired <- sum(!keep); sm <- sm[keep, ]
    n_units_actual <- length(ok_subj)
    n_units_decl <- suppressWarnings(as.numeric(cr$n_units))
    if (is.na(n_units_decl) || n_units_decl != n_units_actual) bulk_fail(NODE, "%s: n_units 声明 %s，实际 %d", did, cr$n_units, n_units_actual)
  } else {
    # 接口 0.2.18 第 2.2 节第 3 步：two_group 把每个样本当一个独立个体，同一受试者多于一个样本即报错
    subj <- sm$subject_id[!is.na(sm$subject_id)]
    if (anyDuplicated(subj))
      bulk_fail(NODE, "%s: two_group 保留的样本里同一 subject_id 出现多于一次（%s），须在 samples 表里并成或减到每人一份", did,
                paste(head(sort(unique(subj[duplicated(subj)]), method = "radix"), 5), collapse = ","))
    n_units_actual <- nrow(sm)  # two_group：流程只作记录，人数由准入核对（接口 2.2）
  }
  grp <- factor(sm[[cr$by]], levels = c(cr$level_ref, cr$level_test))
  if (any(table(grp) < 2)) bulk_fail(NODE, "%s: 某一水平少于 2 个样本", did)
  mat <- suppressWarnings(matrix(as.numeric(as.matrix(ex[, sm$sample_id, drop = FALSE])), nrow = nrow(ex),
                                 dimnames = list(ex$entrez, sm$sample_id)))
  if (any(is.na(mat))) bulk_fail(NODE, "%s: B1 输出含缺失值", did)
  design <- if (opt$design == "paired") model.matrix(~ factor(sm$subject_id, levels = sort(unique(sm$subject_id), method = "radix")) + grp) else model.matrix(~ grp)
  coef <- ncol(design)  # grp 的检验水平在最后一列
  if (kind == "rnaseq_counts") {
    y <- DGEList(mat)
    det <- filterByExpr(y, group = grp)
    y <- y[det, , keep.lib.sizes = FALSE]
    y <- calcNormFactors(y, method = "TMM")
    fit <- eBayes(lmFit(voom(y, design), design))
  } else if (kind == "rnaseq_normalized") {
    # 接口 0.2.3 第 2.3 节：只留保留样本上均值 ≥ 1 的基因，再 eBayes(trend = TRUE)
    det <- rowMeans(mat) >= 1; names(det) <- rownames(mat)
    fit <- eBayes(lmFit(mat[det, , drop = FALSE], design), trend = TRUE)
  } else {
    det <- rep(TRUE, nrow(mat)); names(det) <- rownames(mat)
    fit <- eBayes(lmFit(mat, design))
  }
  tt <- topTable(fit, coef = coef, number = Inf, sort.by = "none", adjust.method = "BH")
  dfz <- fit$df.total
  res <- data.frame(entrez = rownames(mat), logfc = NA_real_, ave_expr = NA_real_, t = NA_real_, df_total = NA_real_,
                    p = NA_real_, q = NA_real_, z = NA_real_, detected = det, stringsAsFactors = FALSE)
  w <- match(rownames(tt), res$entrez)
  res$logfc[w] <- tt$logFC; res$ave_expr[w] <- tt$AveExpr; res$t[w] <- tt$t; res$df_total[w] <- dfz
  res$p[w] <- tt$P.Value; res$q[w] <- tt$adj.P.Val; res$z[w] <- zscoreT(tt$t, df = dfz, approx = FALSE)
  per[[did]] <- res
  summ[[did]] <- list(n_units = n_units_actual, n_unpaired = n_unpaired, n_other_level = n_other,
                      n_detected = sum(det), platform_kind = kind)
}

# ---- 合并与候选 ----
K <- length(per)
# 接口 3.9 第 8 条：meta 含各数据集 B1 输出的全部基因；所有数据集都未测到的基因 z_meta 为 NA、不进候选
genes <- unique(unlist(lapply(per, function(r) r$entrez))); genes <- genes[order(as.numeric(genes))]
zmat <- sapply(per, function(r) r$z[match(genes, r$entrez)])
if (!is.matrix(zmat)) zmat <- matrix(zmat, ncol = K, dimnames = list(genes, names(per)))
detm <- sapply(per, function(r) { v <- r$detected[match(genes, r$entrez)]; v[is.na(v)] <- FALSE; v })
if (!is.matrix(detm)) detm <- matrix(detm, ncol = K)
wts <- sqrt(vapply(summ, function(s) s$n_units, 0))
if (K >= 2) {
  zw <- zmat; zw[!detm] <- 0
  num <- as.vector(zw %*% wts)
  den <- sqrt(as.vector(detm %*% (wts^2)))
  z_meta <- ifelse(den > 0, num / den, NA_real_)
  n_present <- rowSums(detm)
  n_agree <- rowSums(detm & sign(zmat) == sign(z_meta) & sign(zmat) != 0, na.rm = TRUE)
  cand <- present_den * n_present >= present_num * K & agree_den * n_agree >= agree_num * n_present & z_meta != 0  # 整数比较
} else {
  z_meta <- ifelse(detm[, 1], zmat[, 1], NA_real_)
  n_present <- as.integer(detm[, 1]); n_agree <- as.integer(detm[, 1] & zmat[, 1] != 0)
  qv <- per[[1]]$q[match(genes, per[[1]]$entrez)]
  cand <- !is.na(qv) & qv < single_q
}
cand[is.na(cand) | is.na(z_meta)] <- FALSE
is_excl <- genes %in% excl

pick <- function(pool) {
  up <- pool & !is.na(z_meta) & z_meta > 0; dn <- pool & !is.na(z_meta) & z_meta < 0
  ou <- order(-z_meta, as.numeric(genes)); ou <- ou[up[ou]][seq_len(min(n_genes, sum(up)))]
  od <- order(z_meta, as.numeric(genes)); od <- od[dn[od]][seq_len(min(n_genes, sum(dn)))]
  list(up = ou, down = od)
}
sets <- list(full = pick(cand), excl = pick(cand & !is_excl))
if (any(is_excl[unlist(sets$excl)])) bulk_fail(NODE, "剔除版签名含 exclusion 基因")
for (v in names(sets)) if (length(intersect(sets[[v]]$up, sets[[v]]$down))) bulk_fail(NODE, "%s 上调集与下调集有交集", v)

# ---- 输出 ----
od <- file.path(opt$outdir, "b2")
for (did in names(per)) {
  r <- per[[did]]; r <- r[order(as.numeric(r$entrez)), ]
  write_tsv_chr(data.frame(entrez = r$entrez, logfc = fmt_num(r$logfc), ave_expr = fmt_num(r$ave_expr), t = fmt_num(r$t),
                           df_total = fmt_num(r$df_total), p = fmt_num(r$p), q = fmt_num(r$q), z = fmt_num(r$z),
                           detected = fmt_bool(r$detected), stringsAsFactors = FALSE),
                file.path(od, "per_dataset", paste0(did, ".tsv")))
}
write_tsv_chr(data.frame(entrez = genes, z_meta = fmt_num(z_meta), n_present = fmt_int(n_present), n_sign_agree = fmt_int(n_agree),
                         candidate = fmt_bool(cand), excluded = fmt_bool(is_excl), stringsAsFactors = FALSE),
              file.path(od, "meta.tsv"))
sig_rows <- do.call(rbind, lapply(c("full", "excl"), function(v) do.call(rbind, lapply(c("up", "down"), function(dr) {
  ix <- sets[[v]][[dr]]
  if (!length(ix)) return(NULL)
  data.frame(version = v, direction = dr, entrez = genes[ix], rank = seq_along(ix), z_meta = z_meta[ix], stringsAsFactors = FALSE)
}))))
if (is.null(sig_rows)) sig_rows <- data.frame(version = character(), direction = character(), entrez = character(), rank = integer(), z_meta = numeric())
sig_rows <- sig_rows[order(sig_rows$version, sig_rows$direction, as.numeric(sig_rows$entrez), method = "radix"), ]
write_tsv_chr(data.frame(version = sig_rows$version, direction = sig_rows$direction, entrez = sig_rows$entrez,
                         rank = fmt_int(sig_rows$rank), z_meta = fmt_num(sig_rows$z_meta), stringsAsFactors = FALSE),
              file.path(od, "signature.tsv"))
sizes <- lapply(sets, function(s) list(up = length(s$up), down = length(s$down)))
write_json_atomic(list(signature_id = opt$sig, design = opt$design, main_signature = main_sig, K = K, n_candidates = sum(cand),
                       n_genes = n_genes, set_sizes = sizes,
                       short_of_n_genes = I(as.character(unlist(lapply(names(sets), function(v) lapply(c("up", "down"), function(dr)
                         if (length(sets[[v]][[dr]]) < n_genes) paste(v, dr) else NULL))))),
                       datasets = summ), file.path(od, "summary.json"))
result <- if (sum(cand) == 0) "zero_findings" else "success"
reason <- if (result == "success") sprintf("K = %d，候选 %d 个；剔除版上调 %d、下调 %d", K, sum(cand), length(sets$excl$up), length(sets$excl$down)) else
  sprintf("K = %d，没有候选基因，四个集都为空", K)
write_json_atomic(list(type = "module_status", node = "B2", result = result, reason = reason, main_signature = main_sig),
                  file.path(opt$outdir, "status", "b2_status.json"))
