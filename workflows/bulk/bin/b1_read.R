#!/usr/bin/env Rscript
# B1 读入与统一（接口规格 INTERFACE.md 0.2.13 第 1 节），一次处理一个数据集。
# 用法：b1_read.R --expr-datasets <tsv> --samples <tsv> --dataset-id <编号> --outdir <目录>
# expr_path、annotation_path 相对 expr_datasets 表所在目录，不得越出（接口 0.2.11 第 1.1 节）。
# 输出：<outdir>/b1/<dataset_id>/{expr.tsv, samples.tsv, counts.json}
# 字节序用 sort(method = "radix")；Entrez 在排序里按整数（接口第 0 节）。
# - 三种格式的单元格都去掉外层双引号；空单元格与 NA 为缺失，其他非数值写法（null、NaN 等）按坏值报错（第 5 条）；
# - 值域核对只在 include 为 true 的样本列、映射之前的全部特征行上做，缺失值不参与（第 1 条）；
# - rnaseq_normalized 纳入列有缺失值即报错，不再按特征剔除（第 8 条）；
# - ALIAS 回落（1.4 第 1 步）用于 symbol、symbol_entrez 中没有竖线的行，以及 columns 模式回落到符号列的探针（第 3 条）；
#   “经 SYMBOL 已映射到的 Entrez”在整个数据集上先算出（只收 SYMBOL 一对一的特征），再判回落；
# - gene_assignment 取到的 Entrez 不在 org.Hs.eg.db 中的记录先略过，再数一对多（第 4 条）；
# - n_alias_mapped 在第 1 步按特征计，之后被丢掉的也计（第 6 条）。
suppressPackageStartupMessages({ library(optparse); library(jsonlite); library(AnnotationDbi); library(org.Hs.eg.db) })
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(self)), "bulk_common.R"))
NODE <- "B1"

opt <- parse_args(OptionParser(option_list = list(
  make_option("--expr-datasets", dest = "datasets"), make_option("--samples"),
  make_option("--versions"), make_option("--dataset-id", dest = "id"), make_option("--outdir"))))
FLAGS <- c(datasets = "expr-datasets", samples = "samples", id = "dataset-id", outdir = "outdir")
for (k in names(FLAGS)) if (is.null(opt[[k]])) bulk_fail(NODE, "缺少参数 --%s", FLAGS[[k]])
# 接口 0.2.19 第 6 节：给了 --versions 时，在开始分析之前写本进程实际附加的包与 R 的版本（VERSIONS 进程汇总）
write_versions(opt$versions, "B1_READ")

DS_COLS <- c("dataset_id", "gse", "platform_kind", "expr_path", "expr_format", "value_transform", "feature_id_type",
             "annotation_path", "annotation_mode", "annotation_entrez_col", "annotation_symbol_col", "annotation_assignment_col")
SM_COLS <- c("dataset_id", "sample_id", "matrix_column", "include", "subject_id", "subject_status", "group", "timepoint",
             "arm", "age", "sex", "tech_rep_of")
ds_all <- read_tsv_strict(opt$datasets, NODE, DS_COLS)
if (anyDuplicated(ds_all$dataset_id)) bulk_fail(NODE, "datasets 的 dataset_id 重复")
ds <- ds_all[ds_all$dataset_id %in% opt$id, ]
if (nrow(ds) != 1) bulk_fail(NODE, "datasets 中没有 %s", opt$id)
sm_all <- read_tsv_strict(opt$samples, NODE, SM_COLS)
# 接口 0.2.18 第 1.2 节：exclude_reason 为可选列（不纳入的原因）
OPT_COLS <- "exclude_reason"
DUP_REASON <- "\u540c\u4e00\u53d7\u8bd5\u8005\u7684\u91cd\u590d\u6837\u672c"  # “同一受试者的重复样本”（3.10 第 1 条）
extra_cols <- setdiff(names(sm_all), c(SM_COLS, OPT_COLS))
bad_extra <- extra_cols[!grepl("^m_[A-Za-z0-9_]+$", extra_cols)]
if (length(bad_extra)) bulk_fail(NODE, "samples 有规格外的列：%s", paste(bad_extra, collapse = ","))
if (anyDuplicated(sm_all$sample_id)) bulk_fail(NODE, "samples 的 sample_id 重复")
sm <- sm_all[sm_all$dataset_id %in% opt$id, ]
if (!nrow(sm)) bulk_fail(NODE, "samples 中没有数据集 %s 的行", opt$id)
sm$include_l <- parse_bool(sm$include, NODE, "samples.include")
# 接口 0.2.18 第 1.2 节：纳入的行 exclude_reason 须为 NA；写“同一受试者的重复样本”的行，subject_id 须是本数据集某个纳入样本的受试者
n_dup_excl <- 0L
if ("exclude_reason" %in% names(sm)) {
  er <- sm$exclude_reason
  if (any(sm$include_l & !is.na(er))) bulk_fail(NODE, "include 为 true 的样本 exclude_reason 须为 NA：%s",
                                                paste(sm$sample_id[sm$include_l & !is.na(er)], collapse = ","))
  dupx <- !sm$include_l & !is.na(er) & er == DUP_REASON
  kept_subj <- sm$subject_id[sm$include_l & !is.na(sm$subject_id)]
  bad <- dupx & (is.na(sm$subject_id) | !sm$subject_id %in% kept_subj)
  if (any(bad)) bulk_fail(NODE, "exclude_reason 写同一受试者的重复样本，但 subject_id 不是本数据集任何纳入样本的受试者：%s",
                          paste(sm$sample_id[bad], collapse = ","))
  n_dup_excl <- sum(dupx)
}
if (any(is.na(sm$matrix_column))) bulk_fail(NODE, "matrix_column 不能为 NA")
if (anyDuplicated(sm$matrix_column)) bulk_fail(NODE, "同一列被两行引用：%s", paste(unique(sm$matrix_column[duplicated(sm$matrix_column)]), collapse = ","))
if (any(!is.na(sm$sex) & !sm$sex %in% c("F", "M"))) bulk_fail(NODE, "sex 只能是 F、M 或 NA")
if (any(!is.na(sm$subject_status) & !sm$subject_status %in% c("documented", "inferred"))) bulk_fail(NODE, "subject_status 取值不合法")
for (cn in c("age", extra_cols)) {
  v <- sm[[cn]]; num <- suppressWarnings(as.numeric(v))
  if (any(!is.na(v) & (is.na(num) | !is.finite(num)))) bulk_fail(NODE, "%s 须为数值或 NA", cn)
}

kind <- ds$platform_kind; fmt <- ds$expr_format; ftype <- ds$feature_id_type; vt <- ds$value_transform
# 接口 0.2.13 第 1.1 节：skip_lines（整数，默认 0）是读入前跳过的行数，多文件时每个文件都跳；表里没有这一列按 0
skip <- if ("skip_lines" %in% names(ds)) ds$skip_lines else "0"
if (is.na(skip) || !grepl("^[0-9]+$", skip)) bulk_fail(NODE, "skip_lines 须为非负整数：%s", skip)
skip <- as.integer(skip)
if (!kind %in% c("rnaseq_counts", "rnaseq_normalized", "array_log2")) bulk_fail(NODE, "platform_kind 不合法：%s", kind)
if (!fmt %in% c("tsv_genes_by_samples", "geo_series_matrix")) bulk_fail(NODE, "expr_format 不合法：%s", fmt)
if (is.na(vt) || !vt %in% c("none", "log2", "log2p1")) bulk_fail(NODE, "value_transform 须为 none、log2 或 log2p1")
if (kind == "rnaseq_counts" && vt != "none") bulk_fail(NODE, "rnaseq_counts 的 value_transform 须为 none")
if (!ftype %in% c("ensembl", "symbol", "entrez", "symbol_entrez", "probe")) bulk_fail(NODE, "feature_id_type 不合法：%s", ftype)
if ((kind == "array_log2") != (ftype == "probe")) bulk_fail(NODE, "芯片须用 probe 标识，RNA-seq 不能用 probe")

# 平台注释（接口 1.3）：有 !platform_table_begin 与 _end 标记的只读其间的表；否则按普通 TSV
read_annotation <- function(path) {
  x <- read_lines_any(path)
  b <- which(x == "!platform_table_begin")
  if (length(b)) {
    e <- which(x == "!platform_table_end")
    if (length(b) != 1 || length(e) != 1 || e <= b + 1) bulk_fail(NODE, "平台注释表缺少表的起止标记")
    tmp <- tempfile(fileext = ".tsv"); writeLines(x[(b + 1):(e - 1)], tmp)
    return(read_tsv_strict(tmp, NODE))
  }
  read_tsv_strict(path, NODE)
}
ROOT <- normalizePath(dirname(opt$datasets), mustWork = TRUE)
safe_path <- function(rel) {
  if (is.na(rel) || grepl("^/", rel) || any(strsplit(rel, "/", fixed = TRUE)[[1]] %in% c("", ".", ".."))) bulk_fail(NODE, "路径不合法：%s", rel)
  p <- file.path(ROOT, rel)
  if (!file.exists(p)) bulk_fail(NODE, "找不到文件：%s", rel)
  real <- normalizePath(p, mustWork = TRUE)
  if (!startsWith(real, paste0(ROOT, "/"))) bulk_fail(NODE, "路径越出 expr_datasets 表所在目录：%s", rel)
  p
}

# ---- 读表达文件 ----
read_matrix <- function(path) {
  x <- read_lines_any(path)
  if (skip > 0) {
    if (length(x) <= skip) bulk_fail(NODE, "%s 只有 %d 行，不够跳过 skip_lines = %d 行", basename(path), length(x), skip)
    x <- x[-seq_len(skip)]
  }
  if (fmt == "tsv_genes_by_samples" && !grepl("\\.(tsv|txt|csv)(\\.gz)?$", path)) bulk_fail(NODE, "表达文件扩展名须为 .tsv、.txt 或 .csv（可带 .gz）：%s", path)
  sep <- if (fmt == "tsv_genes_by_samples" && grepl("\\.csv(\\.gz)?$", path)) "," else "\t"
  if (fmt == "geo_series_matrix") {
    b <- which(x == "!series_matrix_table_begin"); e <- which(x == "!series_matrix_table_end")
    if (length(b) != 1 || length(e) != 1 || e <= b + 1) bulk_fail(NODE, "series matrix 缺少表的起止标记")
    x <- x[(b + 1):(e - 1)]
  }
  x <- x[nzchar(x)]
  unq <- function(v) sub('^"(.*)"$', "\\1", v)  # 接口 1.3：三种格式都把双引号当引号字符
  hdr <- unq(strsplit(x[1], sep, fixed = TRUE)[[1]])
  if (endsWith(x[1], sep)) hdr <- c(hdr, "")
  if (anyDuplicated(hdr[-1])) bulk_fail(NODE, "表达文件列名重复：%s", paste(unique(hdr[-1][duplicated(hdr[-1])]), collapse = ","))
  body <- x[-1]
  nf <- lengths(regmatches(body, gregexpr(sep, body, fixed = TRUE))) + 1L
  if (any(nf != length(hdr))) bulk_fail(NODE, "表达文件第 %d 行字段数不符", which(nf != length(hdr))[1] + 1L)
  parts <- strsplit(body, sep, fixed = TRUE)
  parts <- lapply(seq_along(parts), function(i) { p <- parts[[i]]; length(p) <- nf[i]; p[is.na(p)] <- ""; p })
  cells <- matrix(unq(unlist(parts, use.names = FALSE)), ncol = length(hdr), byrow = TRUE)
  list(features = cells[, 1], cols = hdr[-1], values = cells[, -1, drop = FALSE])
}
# 多个文件按列拼接：各文件首列须逐行相同（接口 1.3）
paths <- strsplit(ds$expr_path, ";", fixed = TRUE)[[1]]
mxs <- lapply(paths, function(p) read_matrix(safe_path(p)))
mx <- mxs[[1]]
for (m2 in mxs[-1]) {
  if (!identical(m2$features, mx$features)) bulk_fail(NODE, "多个表达文件的首列不是逐行相同")
  mx$cols <- c(mx$cols, m2$cols); mx$values <- cbind(mx$values, m2$values)
}
if (anyDuplicated(mx$cols)) bulk_fail(NODE, "表达文件列名重复：%s", paste(unique(mx$cols[duplicated(mx$cols)]), collapse = ","))
n_read <- length(mx$features)
if (!n_read) bulk_fail(NODE, "表达文件没有数据行")
if (anyDuplicated(mx$features)) bulk_fail(NODE, "表达文件特征名重复（规格未定义同名特征）：%s", mx$features[duplicated(mx$features)][1])

# ---- 样本列对应 ----
inc <- sm[sm$include_l, ]
miss <- setdiff(inc$matrix_column, mx$cols)
if (length(miss)) bulk_fail(NODE, "include 为 true 的样本在表达文件中找不到：%s", paste(miss, collapse = ","))
n_cols_extra <- length(setdiff(mx$cols, sm$matrix_column))
tech <- inc[!is.na(inc$tech_rep_of), ]
main <- inc[is.na(inc$tech_rep_of), ]
if (nrow(tech)) {
  if (!all(tech$tech_rep_of %in% main$sample_id)) bulk_fail(NODE, "tech_rep_of 须指向同一数据集中 include 为 true、本身不是技术重复的样本")
}
vals_raw <- mx$values[, match(inc$matrix_column, mx$cols), drop = FALSE]
colnames(vals_raw) <- inc$sample_id
num <- suppressWarnings(matrix(as.numeric(vals_raw), nrow = nrow(vals_raw), dimnames = dimnames(vals_raw)))
na_tok <- is.na(vals_raw) | vals_raw %in% c("", "NA")  # 接口 1.3：只有空单元格与 NA 是缺失
if (any(is.na(num) & !na_tok)) bulk_fail(NODE, "表达值含非数值：%s", vals_raw[is.na(num) & !na_tok][1])
if (any(is.infinite(num))) bulk_fail(NODE, "表达值含无穷大")
if (kind == "rnaseq_counts") {
  if (any(is.na(num))) bulk_fail(NODE, "RNA-seq 计数含缺失值")
  if (any(num < 0 | num != floor(num))) bulk_fail(NODE, "RNA-seq 计数须为非负整数")
} else {
  # 接口 1.3：按 value_transform 变换，之后作为 log2 尺度；变换后最大值 ≤ 25、中位数在 [0, 16]
  if (vt == "log2") { if (any(num <= 0, na.rm = TRUE)) bulk_fail(NODE, "value_transform = log2 要求全部数值大于 0"); num <- log2(num) }
  if (vt == "log2p1") { if (any(num < 0, na.rm = TRUE)) bulk_fail(NODE, "value_transform = log2p1 要求全部数值非负"); num <- log2(num + 1) }
  if (kind == "rnaseq_normalized" && any(is.na(num))) bulk_fail(NODE, "rnaseq_normalized 在 include 为 true 的样本里有缺失值")
  if (all(is.na(num))) bulk_fail(NODE, "表达值全为缺失")
  mx_v <- max(num, na.rm = TRUE); md_v <- median(num, na.rm = TRUE)
  if (mx_v > 25 || md_v < 0 || md_v > 16) bulk_fail(NODE, "变换后的数值不像 log2 表达：最大值 %.4g、中位数 %.4g", mx_v, md_v)
}

# ---- 映射到 Entrez ----
all_eg <- keys(org.Hs.eg.db, keytype = "ENTREZID")
map_keys <- function(k, keytype) {
  ok <- k %in% keys(org.Hs.eg.db, keytype = keytype)
  res <- vector("list", length(k))
  if (any(ok)) {
    m <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(k[ok]), keytype = keytype, columns = "ENTREZID"))
    m <- m[!is.na(m$ENTREZID), ]
    sp <- split(m$ENTREZID, m[[keytype]])
    res[ok] <- lapply(sp[k[ok]], function(v) sort(unique(v), method = "radix"))
  }
  res
}
# 符号映射（接口 0.2.7 第 1.4 节第 1 步）：先 SYMBOL；映射不上的再按 ALIAS 回落，只接受恰好一个 Entrez、且该号不是本数据集
# 任何特征经 SYMBOL 映射到的；返回 targets 与是否经 ALIAS 回落
map_symbols <- function(sym) {
  t <- lapply(map_keys(sym, "SYMBOL"), function(v) if (is.null(v)) character(0) else v)
  via_symbol <- unique(unlist(t[lengths(t) == 1]))
  need <- which(lengths(t) == 0)
  alias <- rep(FALSE, length(sym))
  if (length(need)) {
    a <- lapply(map_keys(sym[need], "ALIAS"), function(v) if (is.null(v)) character(0) else v)
    ok <- lengths(a) == 1
    ok[ok] <- !(unlist(a[ok]) %in% via_symbol)
    t[need[ok]] <- a[ok]; alias[need[ok]] <- TRUE
  }
  list(targets = t, alias = alias)
}
split_multi <- function(v) lapply(strsplit(ifelse(is.na(v), "", v), "///|;"), function(p) { p <- trimws(p); unique(p[nzchar(p)]) })
alias_used <- rep(FALSE, n_read)
if (ftype == "entrez") {
  targets <- lapply(mx$features, function(f) if (f %in% all_eg) f else character(0))
} else if (ftype == "ensembl") {
  targets <- map_keys(sub("\\..*$", "", mx$features), "ENSEMBL")
} else if (ftype == "symbol") {
  ms <- map_symbols(mx$features); targets <- ms$targets; alias_used <- ms$alias
} else if (ftype == "symbol_entrez") {
  # “符号|Entrez”取竖线后的 Entrez（须在 org.Hs.eg.db 中）；没有竖线的按符号映射
  has_bar <- grepl("|", mx$features, fixed = TRUE)
  targets <- rep(list(character(0)), n_read)
  eg_part <- sub("^.*\\|", "", mx$features[has_bar])
  targets[has_bar] <- lapply(eg_part, function(e) if (e %in% all_eg) e else character(0))
  if (any(!has_bar)) { ms <- map_symbols(mx$features[!has_bar]); targets[!has_bar] <- ms$targets; alias_used[!has_bar] <- ms$alias }
} else {
  ann <- read_annotation(safe_path(ds$annotation_path))
  idc <- names(ann)[1]
  if (anyDuplicated(ann[[idc]])) bulk_fail(NODE, "平台注释表探针重复")
  row <- match(mx$features, ann[[idc]])
  mode <- ds$annotation_mode
  if (is.na(mode) || !mode %in% c("columns", "gene_assignment")) bulk_fail(NODE, "annotation_mode 须为 columns 或 gene_assignment")
  if (mode == "gene_assignment") {
    ac <- ds$annotation_assignment_col
    if (is.na(ac) || !ac %in% names(ann)) bulk_fail(NODE, "注释表没有 gene_assignment 列：%s", ac)
    # 按 “///” 切成记录，每条按 “//” 切分去空格，取第 5 段为 Entrez（不是正整数的略过）；不同 Entrez 多于一个算一对多
    targets <- lapply(ann[[ac]][row], function(cell) {
      if (is.na(cell)) return(character(0))
      recs <- strsplit(cell, "///", fixed = TRUE)[[1]]
      e <- vapply(recs, function(r) { f <- trimws(strsplit(r, "//", fixed = TRUE)[[1]]); if (length(f) >= 5) f[5] else "" }, "", USE.NAMES = FALSE)
      e <- unique(e[grepl("^[1-9][0-9]*$", e) & e %in% all_eg])  # ：不在 org.Hs.eg.db 中的记录先略过
      sort(e, method = "radix")
    })
    targets[is.na(row)] <- list(character(0))
  } else {
  ec <- ds$annotation_entrez_col; sc <- ds$annotation_symbol_col
  if (is.na(ec) && is.na(sc)) bulk_fail(NODE, "芯片须给 annotation_entrez_col 或 annotation_symbol_col")
  for (cc in c(ec, sc)) if (!is.na(cc) && !cc %in% names(ann)) bulk_fail(NODE, "注释表没有列 %s", cc)
  e_cand <- if (!is.na(ec)) split_multi(ann[[ec]][row]) else rep(list(character(0)), length(row))
  s_cand <- if (!is.na(sc)) split_multi(ann[[sc]][row]) else rep(list(character(0)), length(row))
  # 接口 1.3：Entrez 单元格多于一个号算一对多；只有一个号但不在 org.Hs.eg.db 中算映射不上（不回落）；
  # 再按条件走 ALIAS），取并集。两遍：先在整个数据集上算出“经 SYMBOL 已映射到的 Entrez”（只收各段都经 SYMBOL 映射到、并集恰为一个号
  # 的回落探针；经注释 Entrez 列映射的探针不计入），再判别名回落
  uniq_sorted <- function(v) if (is.null(v) || !length(v)) character(0) else sort(unique(v), method = "radix")
  targets <- lapply(seq_along(row), function(i) {
    e <- e_cand[[i]]
    if (length(e) > 1) return(e)
    if (length(e) == 1) return(if (e %in% all_eg) e else character(0))
    character(0)
  })
  fb <- which(!is.na(row) & lengths(e_cand) == 0 & lengths(s_cand) > 0)
  if (length(fb)) {
    seg_sym <- lapply(s_cand[fb], function(sy) lapply(map_keys(sy, "SYMBOL"), function(v) if (is.null(v)) character(0) else v))
    sym_union <- lapply(seg_sym, function(l) uniq_sorted(unlist(l)))
    all_by_symbol <- vapply(seg_sym, function(l) all(lengths(l) > 0), TRUE)
    via_symbol <- unique(unlist(sym_union[all_by_symbol & lengths(sym_union) == 1]))
    for (j in seq_along(fb)) {
      need <- which(lengths(seg_sym[[j]]) == 0)
      got <- sym_union[[j]]
      if (length(need)) {
        a <- lapply(map_keys(s_cand[[fb[j]]][need], "ALIAS"), function(v) if (is.null(v)) character(0) else v)
        ok <- lengths(a) == 1
        ok[ok] <- !(unlist(a[ok]) %in% via_symbol)
        if (any(ok)) { got <- uniq_sorted(c(got, unlist(a[ok]))); alias_used[fb[j]] <- TRUE }
      }
      targets[[fb[j]]] <- got
    }
  }
  targets[is.na(row)] <- list(character(0))
  }
}
nt <- lengths(targets)
step <- rep("kept", n_read)
step[nt == 0] <- "unmapped"
step[nt > 1] <- "multimapped"
if (kind != "rnaseq_counts") step[step == "kept" & rowSums(is.na(num)) > 0] <- "missing_value"
keep <- step == "kept"
entrez <- vapply(targets, function(v) if (length(v) == 1) v else NA_character_, "")

# ---- 技术重复合并 ----
X <- num[keep, , drop = FALSE]
feat <- mx$features[keep]; eg <- entrez[keep]
merged <- X[, main$sample_id, drop = FALSE]
if (nrow(tech)) {
  for (sid in unique(tech$tech_rep_of)) {
    reps <- tech$sample_id[tech$tech_rep_of == sid]
    merged[, sid] <- if (kind == "rnaseq_counts") X[, sid] + rowSums(X[, reps, drop = FALSE]) else rowMeans(X[, c(sid, reps), drop = FALSE])
  }
}

# ---- 同一 Entrez 的多个特征：保留平均表达最高的 ----
avg <- if (kind == "rnaseq_counts") {
  libs <- colSums(merged)
  if (any(libs <= 0)) bulk_fail(NODE, "有样本的已映射特征计数和为 0")
  rowMeans(sweep(merged, 2, libs, "/") * 1e6)
} else rowMeans(merged)
o <- order(eg, -avg, feat, method = "radix")
first <- !duplicated(eg[o])
win <- o[first]
step_kept_idx <- which(keep)
step[step_kept_idx[setdiff(seq_along(eg), win)]] <- "collapsed"
out <- merged[win, , drop = FALSE]; out_eg <- eg[win]
ro <- order(as.numeric(out_eg)); co <- sort(colnames(out), method = "radix")
out <- out[ro, co, drop = FALSE]; out_eg <- out_eg[ro]

# ---- 自检：计数守恒（接口第 5 节）----
# 不经 merged/out 的计算路径：在读入的原始数值上，按最终分类为 kept 的特征行，逐个主样本把它和它的技术重复的列和加起来，
# 须等于输出里该样本的列和
if (kind == "rnaseq_counts") {
  raw_kept <- num[step == "kept", , drop = FALSE]
  if (nrow(raw_kept) != nrow(out)) bulk_fail(NODE, "计数不守恒：保留的特征行数 %d 与输出行数 %d 不同", nrow(raw_kept), nrow(out))
  for (sid in main$sample_id) {
    cols <- c(sid, tech$sample_id[tech$tech_rep_of == sid])
    if (sum(raw_kept[, cols]) != sum(out[, sid])) bulk_fail(NODE, "计数不守恒：样本 %s", sid)
  }
}

counts <- list(n_features_read = n_read, n_unmapped = sum(step == "unmapped"), n_multimapped = sum(step == "multimapped"),
               n_missing_value = sum(step == "missing_value"), n_collapsed = sum(step == "collapsed"), n_kept = nrow(out),
               n_columns_extra = n_cols_extra, n_tech_rep_merged = nrow(tech), n_alias_mapped = sum(alias_used),  # ：第 1 步按特征计，之后被丢掉的也计
               n_excluded_same_subject = n_dup_excl,
               orgdb_version = as.character(packageVersion("org.Hs.eg.db")), platform_kind = kind)
if (counts$n_unmapped + counts$n_multimapped + counts$n_missing_value + counts$n_collapsed + counts$n_kept != n_read)
  bulk_fail(NODE, "特征计数不平衡")

od <- file.path(opt$outdir, "b1", opt$id)
vals <- if (kind == "rnaseq_counts") apply(out, 2, fmt_int) else apply(out, 2, fmt_num)
if (!is.matrix(vals)) vals <- matrix(vals, nrow = nrow(out), dimnames = list(NULL, colnames(out)))
expr_df <- data.frame(entrez = out_eg, vals, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv_chr(expr_df, file.path(od, "expr.tsv"))
sm_out <- main[radix_order(main$sample_id), setdiff(names(main), "include_l")]  # 被并入的技术重复行去掉（接口 1.4 第 4 步）
sm_out[] <- lapply(sm_out, function(v) ifelse(is.na(v), "NA", v))
write_tsv_chr(sm_out, file.path(od, "samples.tsv"))
write_json_atomic(counts, file.path(od, "counts.json"))
