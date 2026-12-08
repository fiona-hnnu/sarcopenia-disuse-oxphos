#!/usr/bin/env Rscript
# B3 解释比例（接口规格 INTERFACE.md 0.2.14 第 3 节）：逐队列 Y、D、两个模型、偏相关 ρ 与 κ = P/ρ²、线粒体代理参照 M 与 κ_rel，分层自助法；
# β_T 权重下的加权比值合并与联合自助法；表达匹配的随机基因集零分布；对数用的输出（重抽索引、随机集、分层、U、d_raw）。
# 用法：b3_explain.R --b1-root <目录> --signature <b2 signature.tsv> --gene-sets <tsv> --cohorts <tsv> --exclusion <tsv>
#        --seed-boot <int> [--seed-null <int>] [--signature-version excl] [--outcome-set HALLMARK_OXIDATIVE_PHOSPHORYLATION]
#        [--fiber-covariate false] [--coverage-min 0.8] [--min-group-n 5] [--n-boot 2000] [--max-void-frac 0.05]
#        [--n-null 0] [--resample-index <tsv>] [--random-sets <tsv>] --outdir <目录>
#
# 规格未写死、实现时取的读法（列入下一轮提问）：
# - 零分布要求进合并的队列不少于 2 个；不足时零分布各量写 NA，汇总写原因；
# - n_kappa_na_joint 计有效联合轮中 κ* 无定义的轮（合并 β_T* = 0 或合并 ρ²* = 0）。
suppressPackageStartupMessages({ library(optparse); library(jsonlite); library(edgeR); library(singscore); library(metafor) })
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(self)), "bulk_common.R"))
NODE <- "B3"
seed_all <- function(s) set.seed(s, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
FIBER_SLOW <- "FIBER_SLOW"; FIBER_FAST <- "FIBER_FAST"
REML_CTRL <- list(threshold = 1e-12, maxiter = 1000)

opt <- parse_args(OptionParser(option_list = list(
  make_option("--b1-root", dest = "b1"), make_option("--signature"), make_option("--gene-sets", dest = "gene_sets"),
  make_option("--cohorts"), make_option("--exclusion"),
  make_option("--signature-version", dest = "sig_version", default = "excl"),
  make_option("--signature-main", dest = "sig_main"),
  make_option("--outcome-set", dest = "outcome_set", default = "HALLMARK_OXIDATIVE_PHOSPHORYLATION"),
  make_option("--fiber-covariate", dest = "fiber", default = "false"),
  make_option("--coverage-min", dest = "coverage_min", default = "0.8"),
  make_option("--min-group-n", dest = "min_group_n", default = "5"),
  make_option("--n-boot", dest = "n_boot", default = "2000"),
  make_option("--seed-boot", dest = "seed_boot"),
  make_option("--max-void-frac", dest = "max_void", default = "0.05"),
  make_option("--n-null", dest = "n_null", default = "0"),
  make_option("--seed-null", dest = "seed_null"),
  make_option("--resample-index", dest = "resample_index"), make_option("--random-sets", dest = "random_sets"),
  make_option("--versions"), make_option("--outdir"))))
FLAGS <- c(b1 = "b1-root", signature = "signature", gene_sets = "gene-sets", cohorts = "cohorts", exclusion = "exclusion",
           sig_main = "signature-main", seed_boot = "seed-boot", outdir = "outdir")
for (k in names(FLAGS)) if (is.null(opt[[k]])) bulk_fail(NODE, "缺少参数 --%s", FLAGS[[k]])
# 接口 0.2.19 第 6 节：给了 --versions 时，在开始分析之前写本进程实际附加的包与 R 的版本（VERSIONS 进程汇总）
write_versions(opt$versions, "B3_EXPLAIN")
# 3.9 第 24 条：所用签名来源（B2 节点）的 main_signature，原样写进 pooled.tsv 的 signature_main 与状态文件
sig_main <- parse_bool(opt$sig_main, NODE, "signature_main")
num_arg <- function(v, name, lo = -Inf, hi = Inf, lo_open = FALSE, hi_open = FALSE, integer = FALSE) {
  x <- suppressWarnings(as.numeric(v))
  if (length(x) != 1 || is.na(x) || !is.finite(x) || !grepl("^-?[0-9.eE+-]+$", v)) bulk_fail(NODE, "%s 须为数值：%s", name, v)
  if (integer && x != floor(x)) bulk_fail(NODE, "%s 须为整数：%s", name, v)
  if ((lo_open && x <= lo) || (!lo_open && x < lo) || (hi_open && x >= hi) || (!hi_open && x > hi)) bulk_fail(NODE, "%s 超出范围：%s", name, v)
  x
}
if (!opt$sig_version %in% c("full", "excl")) bulk_fail(NODE, "signature_version 须为 full 或 excl")
use_fiber <- parse_bool(opt$fiber, NODE, "fiber_covariate")
coverage_min <- num_arg(opt$coverage_min, "coverage_min", 0, 1, lo_open = TRUE)
min_group_n <- num_arg(opt$min_group_n, "min_group_n", 2, integer = TRUE)
n_boot <- num_arg(opt$n_boot, "n_boot", 100, integer = TRUE)
seed_boot <- num_arg(opt$seed_boot, "seed_boot", integer = TRUE)
max_void <- num_arg(opt$max_void, "max_void_frac", 0, 1, hi_open = TRUE)
n_null <- num_arg(opt$n_null, "n_null", 0, 10000, integer = TRUE)
do_null <- n_null > 0 || !is.null(opt$random_sets)
if (do_null && opt$sig_version != "excl") bulk_fail(NODE, "零分布只能与 signature_version = excl 同用")
seed_null <- if (!is.null(opt$seed_null)) num_arg(opt$seed_null, "seed_null", integer = TRUE) else NA
if (do_null && is.null(opt$random_sets) && is.na(seed_null)) bulk_fail(NODE, "n_null > 0 时须给 seed_null")

# ---- 输入表 ----
sig <- read_tsv_strict(opt$signature, NODE, c("version", "direction", "entrez", "rank", "z_meta"))
sig <- sig[sig$version == opt$sig_version, ]
if (!all(sig$direction %in% c("up", "down"))) bulk_fail(NODE, "signature 的 direction 只能是 up 或 down")
if (!all(grepl("^[1-9][0-9]*$", sig$rank)) || anyDuplicated(paste(sig$direction, sig$rank)))
  bulk_fail(NODE, "signature 的 rank 须为正整数，且同一方向内不重复")
sig_rank <- setNames(as.numeric(sig$rank), paste(sig$direction, sig$entrez))  # 随机集写出时用（3.9 第 4 条）
ord_rank <- function(dr) { x <- sig[sig$direction == dr, ]; x$entrez[order(as.numeric(x$rank))] }
up_all <- ord_rank("up"); dn_all <- ord_rank("down")
# 3.9 第 27 条：上调集或下调集为空时不报错，覆盖率记 0、各队列 low_coverage，全部 low_coverage 时 not_applicable
sig_empty <- !length(up_all) || !length(dn_all)
frac <- function(a, b) if (length(b)) length(a) / length(b) else 0
gs <- read_tsv_strict(opt$gene_sets, NODE, c("set_name", "entrez"))
get_set <- function(nm) { v <- unique(gs$entrez[gs$set_name == nm]); if (!length(v)) bulk_fail(NODE, "gene_sets 中没有 %s", nm); v }
outcome <- get_set(opt$outcome_set)
slow <- if (use_fiber) get_set(FIBER_SLOW) else character(0)
fast <- if (use_fiber) get_set(FIBER_FAST) else character(0)
excl <- read_tsv_strict(opt$exclusion, NODE, "entrez")$entrez
coh <- read_tsv_strict(opt$cohorts, NODE, c("cohort_id", "case_level", "control_level", "covariates", "in_pool", "n_case", "n_control"))
if (anyDuplicated(coh$cohort_id)) bulk_fail(NODE, "cohorts 的 cohort_id 重复")
coh$in_pool_l <- parse_bool(coh$in_pool, NODE, "cohorts.in_pool")
coh <- coh[radix_order(coh$cohort_id), ]
int_order <- function(e) e[order(as.numeric(e))]

# ---- 组内标准化（接口 3.2）：全体均值，除以合并的组内标准差（各组离差平方和 / (N − 2)）；m 为抽中次数 ----
const_in_groups <- function(M, g, m) {  # 接口 0.2.1 第 3.3 节：“分母为 0”按每一组内全部相等精确判断
  on <- m > 0; i1 <- on & g == 1; i0 <- on & g == 0
  same <- function(ix) { X <- M[, ix, drop = FALSE]; apply(X, 1, function(r) all(r == r[1])) }
  same(i1) & same(i0)
}
wg_rows <- function(M, g, m) {  # 行为变量；任一行分母为 0 返回 NULL
  if (any(const_in_groups(M, g, m))) return(NULL)
  N <- sum(m); m1 <- m * g; m0 <- m * (1 - g)
  mu <- as.vector(M %*% m) / N
  mu1 <- as.vector(M %*% m1) / sum(m1); mu0 <- as.vector(M %*% m0) / sum(m0)
  ss <- as.vector(((M - mu1)^2) %*% m1) + as.vector(((M - mu0)^2) %*% m0)
  s <- sqrt(ss / (N - 2))
  (M - mu) / s
}
wg <- function(x, g, m) { z <- wg_rows(matrix(x, nrow = 1), g, m); if (is.null(z)) NULL else as.vector(z) }
fit_g <- function(y, X, idx) {
  Xe <- X[idx, , drop = FALSE]; q <- qr(Xe, tol = 1e-7)
  if (q$rank < ncol(Xe)) return(NA_real_)
  qr.coef(q, y[idx])[2]
}
q7 <- function(x, p) unname(quantile(x, p, type = 7, names = FALSE))

# 一个队列在抽中次数 m 下的估计；d_raw 可换成随机集的打分
estimate <- function(pre, m, d_raw = pre$d_raw, y_fixed = NULL, fiber_fixed = NULL, with_ref = TRUE) {
  idx <- rep(seq_along(m), m); g <- pre$g
  if (is.null(y_fixed)) {
    zo <- wg_rows(pre$E_out, g, m); if (is.null(zo)) return(NULL)
    y <- wg(colMeans(zo), g, m); if (is.null(y)) return(NULL)
  } else y <- y_fixed
  d <- wg(d_raw, g, m); if (is.null(d)) return(NULL)
  cov <- pre$cov; f <- NULL
  if (use_fiber) {
    if (is.null(fiber_fixed)) {
      zs <- wg_rows(pre$E_slow, g, m); zf <- wg_rows(pre$E_fast, g, m)
      if (is.null(zs) || is.null(zf)) return(NULL)
      f <- wg(colMeans(zs) - colMeans(zf), g, m); if (is.null(f)) return(NULL)
    } else f <- fiber_fixed
    cov <- cbind(cov, fiber = f)
  }
  XT <- cbind(1, G = g, cov)
  bt <- fit_g(y, XT, idx); ba <- fit_g(y, cbind(1, G = g, D = d, cov), idx)
  if (is.na(bt) || is.na(ba)) return(NULL)
  # 第 8 步：Y 与 D 在给定 G、协变量（+ 纤维分数）下的偏相关，残差按多重集计
  q <- qr(XT[idx, , drop = FALSE], tol = 1e-7)
  ey <- qr.resid(q, y[idx]); ed <- qr.resid(q, d[idx])
  den <- sqrt(sum(ey^2) * sum(ed^2))
  rho <- if (den > 0) sum(ey * ed) / den else NA_real_
  pp <- if (bt != 0) (bt - ba) / bt else NA_real_
  kap <- if (!is.na(pp) && !is.na(rho) && rho != 0) pp / rho^2 else NA_real_
  res <- list(beta_t = bt, beta_a = ba, delta = bt - ba, p = pp, rho = rho, kappa = kap, y = y, d = d, fiber = f)
  if (with_ref) {
    # 第 9 步：线粒体代理参照分数 M（算法同 Y），代替 D 放进第 7、8 步
    zr <- wg_rows(pre$E_ref, g, m); if (is.null(zr)) return(NULL)
    mm <- wg(colMeans(zr), g, m); if (is.null(mm)) return(NULL)
    bam <- fit_g(y, cbind(1, G = g, M = mm, cov), idx); if (is.na(bam)) return(NULL)
    em <- qr.resid(q, mm[idx]); den_m <- sqrt(sum(ey^2) * sum(em^2))
    rho_ref <- if (den_m > 0) sum(ey * em) / den_m else NA_real_
    p_ref <- if (bt != 0) (bt - bam) / bt else NA_real_
    k_ref <- if (!is.na(p_ref) && !is.na(rho_ref) && rho_ref != 0) p_ref / rho_ref^2 else NA_real_
    res <- c(res, list(delta_ref = bt - bam, p_ref = p_ref, rho_ref = rho_ref, kappa_ref = k_ref, m = mm,
                       kappa_rel = if (!is.na(kap) && !is.na(k_ref) && k_ref != 0) kap / k_ref else NA_real_))
  }
  res
}

# ---- 逐队列的准备 ----
pre_all <- list(); rows <- list(); groups <- list(); universes <- list()
for (i in seq_len(nrow(coh))) {
  cr <- coh[i, ]; cid <- cr$cohort_id
  d <- file.path(opt$b1, "b1", cid)
  if (!dir.exists(d)) bulk_fail(NODE, "cohorts 引用的数据集没有 B1 输出：%s", cid)
  kind <- fromJSON(file.path(d, "counts.json"))$platform_kind
  ex <- read_tsv_strict(file.path(d, "expr.tsv"), NODE, "entrez")
  sm <- read_tsv_strict(file.path(d, "samples.tsv"), NODE, c("sample_id", "subject_id", "group", "age", "sex", "tech_rep_of"))
  sm <- sm[is.na(sm$tech_rep_of), ]
  case_lv <- strsplit(cr$case_level, ";", fixed = TRUE)[[1]]; ctrl_lv <- strsplit(cr$control_level, ";", fixed = TRUE)[[1]]
  if (length(intersect(case_lv, ctrl_lv))) bulk_fail(NODE, "%s: case_level 与 control_level 有重叠", cid)
  for (lv in c(case_lv, ctrl_lv)) if (!lv %in% sm$group) bulk_fail(NODE, "%s: 没有组别 %s", cid, lv)
  sm <- sm[sm$group %in% c(case_lv, ctrl_lv), ]
  # 接口 0.2.18 第 3.10 节第 3 条：纳入样本里同一受试者多于一个样本即报错（每个样本按一个独立个体计）
  subj <- sm$subject_id[!is.na(sm$subject_id)]
  if (anyDuplicated(subj))
    bulk_fail(NODE, "%s: 纳入样本里同一 subject_id 出现多于一次（%s），须在 samples 表里并成或减到每人一份", cid,
              paste(head(sort(unique(subj[duplicated(subj)]), method = "radix"), 5), collapse = ","))
  sm <- sm[radix_order(sm$sample_id), ]
  g <- as.numeric(sm$group %in% case_lv)
  n_case <- sum(g == 1); n_ctrl <- sum(g == 0)
  # 接口 0.2.11 第 3.1 节：纳入样本的实际人数须等于 cohorts 表（与输入登记绑定）的 n_case、n_control
  decl <- suppressWarnings(as.numeric(c(cr$n_case, cr$n_control)))
  if (any(is.na(decl)) || decl[1] != n_case || decl[2] != n_ctrl)
    bulk_fail(NODE, "%s: 纳入样本的人数（病例 %d、对照 %d）与 cohorts 表的 n_case、n_control（%s、%s）不等", cid, n_case, n_ctrl, cr$n_case, cr$n_control)
  groups[[cid]] <- list(ctrl = which(g == 0), case = which(g == 1), n = length(g), sample_id = sm$sample_id)
  covs <- if (is.na(cr$covariates)) character(0) else strsplit(cr$covariates, ";", fixed = TRUE)[[1]]
  if (any(!covs %in% c("age", "sex")) || anyDuplicated(covs)) bulk_fail(NODE, "%s: covariates 取值不合法", cid)
  cov <- matrix(nrow = nrow(sm), ncol = 0)
  if ("age" %in% covs) {
    a <- suppressWarnings(as.numeric(sm$age))
    if (any(is.na(a))) bulk_fail(NODE, "%s: age 有缺失", cid)
    cov <- cbind(cov, age = a)
  }
  if ("sex" %in% covs) {
    if (any(is.na(sm$sex)) || any(!sm$sex %in% c("F", "M"))) bulk_fail(NODE, "%s: sex 有缺失或取值不合法", cid)
    tb <- table(factor(sm$sex, levels = c("F", "M")), g)
    if (any(tb < 3)) bulk_fail(NODE, "%s: sex 须在每组 F、M 都不少于 3 人", cid)
    cov <- cbind(cov, sexM = as.numeric(sm$sex == "M"))
  }
  mat <- suppressWarnings(matrix(as.numeric(as.matrix(ex[, sm$sample_id, drop = FALSE])), nrow = nrow(ex),
                                 dimnames = list(ex$entrez, sm$sample_id)))
  if (any(is.na(mat))) bulk_fail(NODE, "%s: B1 输出含缺失值", cid)
  if (kind == "rnaseq_counts") {
    y <- DGEList(mat); keep <- filterByExpr(y, group = factor(g))
    y <- y[keep, , keep.lib.sizes = FALSE]
    y <- calcNormFactors(y, method = "TMM")
    E <- cpm(y, log = TRUE)
  } else if (kind == "rnaseq_normalized") {
    E <- mat[rowMeans(mat) >= 1, , drop = FALSE]  # 接口 0.2.3 第 3.2 节第 1 步：U = 纳入样本上均值 ≥ 1 的基因
  } else E <- mat
  U <- rownames(E); universes[[cid]] <- U
  R <- if (opt$sig_version == "excl") setdiff(U, excl) else U
  one <- rep(1, length(g))
  usable <- function(set) {  # 集合 ∩ U，去掉每组内全部相等的基因（接口 3.2 第 3 步、3.3）
    v <- intersect(set, U); if (!length(v)) return(v)
    v[!const_in_groups(E[v, , drop = FALSE], g, one)]
  }
  up <- intersect(up_all, R); dn <- intersect(dn_all, R); oc <- usable(outcome)
  cv <- c(up = frac(up, up_all), down = frac(dn, dn_all), outcome = length(oc) / length(outcome))
  sl <- fs <- character(0)
  if (use_fiber) { sl <- usable(slow); fs <- usable(fast); cv <- c(cv, fiber_slow = length(sl) / length(slow), fiber_fast = length(fs) / length(fast)) }
  ref_all <- setdiff(unique(excl), outcome); rf <- usable(ref_all)  # 第 9 步：exclusion 中不属于结局集的基因
  cv <- c(cv, ref = if (length(ref_all)) length(rf) / length(ref_all) else 0)
  small <- min(n_case, n_ctrl) < min_group_n
  row <- list(cohort_id = cid, n_case = n_case, n_control = n_ctrl, covariates = if (length(covs)) paste(covs, collapse = ";") else NA,
              n_universe = length(U), n_rank_universe = length(R), cov_up = cv[["up"]], cov_down = cv[["down"]],
              cov_outcome = cv[["outcome"]], cov_fiber_slow = if (use_fiber) cv[["fiber_slow"]] else NA,
              cov_fiber_fast = if (use_fiber) cv[["fiber_fast"]] else NA, cov_ref = cv[["ref"]], in_pool = cr$in_pool_l,
              status = if (small) "small_group" else "ok", status_detail = if (small) sprintf("病例 %d、对照 %d，少于 %d", n_case, n_ctrl, min_group_n) else NA)
  if (any(cv < coverage_min)) {
    row$status <- "low_coverage"; row$status_detail <- paste(names(cv)[cv < coverage_min], collapse = ";")
    rows[[cid]] <- row; next
  }
  ranks <- rankGenes(E[R, , drop = FALSE])
  d_raw <- simpleScore(ranks, upSet = up, downSet = dn, centerScore = TRUE, knownDirection = TRUE)$TotalScore
  pre <- list(g = g, cov = cov, E_out = E[oc, , drop = FALSE], E_ref = E[rf, , drop = FALSE], d_raw = d_raw, ranks = ranks, E = E, U = U,
              sample_id = sm$sample_id, E_slow = E[sl, , drop = FALSE], E_fast = E[fs, , drop = FALSE])
  est <- estimate(pre, one)
  if (is.null(est)) bulk_fail(NODE, "%s: 全样本上不可估计（标准化分母为 0 或模型矩阵不满秩）", cid)
  pre$est <- est
  pre_all[[cid]] <- pre; rows[[cid]] <- row
}

# ---- 自助法（接口 3.3） ----
ri <- NULL
if (!is.null(opt$resample_index)) {
  ri <- read_tsv_strict(opt$resample_index, NODE, c("cohort_id", "round", "sample_id", "times"))
  ri$round <- suppressWarnings(as.integer(ri$round)); ri$times <- suppressWarnings(as.integer(ri$times))
  if (any(is.na(ri$round) | is.na(ri$times) | ri$times < 0)) bulk_fail(NODE, "resample_index 的 round、times 须为非负整数")
  if (!all(names(pre_all) %in% ri$cohort_id)) bulk_fail(NODE, "resample_index 须覆盖全部不是 low_coverage 的队列")
  if (!all(ri$cohort_id %in% names(pre_all))) bulk_fail(NODE, "resample_index 含不属于任何可估计队列的 cohort_id：%s",
                                                       paste(setdiff(unique(ri$cohort_id), names(pre_all)), collapse = ", "))
}
seed_all(seed_boot)
boot <- list(); ri_out <- list()
for (cid in coh$cohort_id) {
  gr <- groups[[cid]]; pre <- pre_all[[cid]]
  BCOL <- c("beta_t", "beta_a", "delta", "p", "rho", "delta_ref", "rho_ref")
  out <- matrix(NA_real_, n_boot, length(BCOL), dimnames = list(NULL, BCOL))
  valid <- logical(n_boot); mlist <- vector("list", n_boot)
  if (!is.null(ri) && !is.null(pre)) {
    r <- ri[ri$cohort_id == cid, ]
    if (!all(r$sample_id %in% gr$sample_id)) bulk_fail(NODE, "resample_index 的 %s 含不在队列中的样本", cid)
    if (!setequal(unique(r$round), seq_len(n_boot))) bulk_fail(NODE, "resample_index 的 %s 轮次须恰为 1..%d", cid, n_boot)
    if (anyDuplicated(paste(r$round, r$sample_id))) bulk_fail(NODE, "resample_index 的 %s 有重复行", cid)
  }
  for (b in seq_len(n_boot)) {
    if (is.null(ri)) {  # 全部队列都消耗随机数，覆盖率不过的也消耗
      ic <- gr$ctrl[sample.int(length(gr$ctrl), length(gr$ctrl), replace = TRUE)]
      ik <- gr$case[sample.int(length(gr$case), length(gr$case), replace = TRUE)]
      m <- tabulate(c(ic, ik), nbins = gr$n)
    } else if (!is.null(pre)) {
      rb <- r[r$round == b, ]
      m <- numeric(gr$n); m[match(rb$sample_id, gr$sample_id)] <- rb$times
      if (sum(m[gr$ctrl]) != length(gr$ctrl) || sum(m[gr$case]) != length(gr$case))
        bulk_fail(NODE, "resample_index 的 %s 第 %d 轮各组抽中次数之和不等于组大小", cid, b)
    } else next
    if (is.null(pre)) next
    mlist[[b]] <- m
    e <- estimate(pre, m)
    if (!is.null(e) && !is.na(e$rho) && !is.na(e$rho_ref)) {
      out[b, ] <- c(e$beta_t, e$beta_a, e$delta, e$p, e$rho, e$delta_ref, e$rho_ref); valid[b] <- TRUE
    }
  }
  if (is.null(pre)) next
  ri_out[[cid]] <- mlist
  row <- rows[[cid]]
  row$n_void <- sum(!valid)
  pooled_candidate <- row$in_pool && row$status == "ok"
  if (row$n_void > max_void * n_boot) {
    if (pooled_candidate) bulk_fail(NODE, "%s: 作废 %d 轮，超过 max_void_frac × n_boot（进合并的队列）", cid, row$n_void)
    row$status_detail <- paste(na.omit(c(row$status_detail, sprintf("作废 %d 轮，超过上限（不进合并，只记录）", row$n_void))), collapse = "；")
  }
  v <- out[valid, , drop = FALSE]
  for (k in c("beta_t", "beta_a", "delta", "rho")) {
    row[[k]] <- pre$est[[k]]; row[[paste0(k, "_lo")]] <- q7(v[, k], 0.025); row[[paste0(k, "_hi")]] <- q7(v[, k], 0.975)
  }
  pv <- v[v[, "beta_t"] != 0, "p"]
  row$n_p_inf <- sum(v[, "beta_t"] == 0)
  row$p <- pre$est$p; row$p_lo <- q7(pv, 0.025); row$p_hi <- q7(pv, 0.975)
  kv <- v[v[, "beta_t"] != 0 & v[, "rho"] != 0, , drop = FALSE]; kv <- kv[, "p"] / kv[, "rho"]^2
  row$kappa <- pre$est$kappa; row$kappa_lo <- q7(kv, 0.025); row$kappa_hi <- q7(kv, 0.975)
  # 参照：P_ref 剔除 β_T* = 0；κ_ref 再剔除 ρ_ref* = 0；κ_rel 剔除任一无定义的轮
  bt_ok <- v[, "beta_t"] != 0
  pr <- v[bt_ok, "delta_ref"] / v[bt_ok, "beta_t"]
  row$delta_ref_main <- pre$est$delta_ref
  row$p_ref <- pre$est$p_ref; row$p_ref_lo <- q7(pr, 0.025); row$p_ref_hi <- q7(pr, 0.975)
  row$rho_ref <- pre$est$rho_ref; row$rho_ref_lo <- q7(v[, "rho_ref"], 0.025); row$rho_ref_hi <- q7(v[, "rho_ref"], 0.975)
  kr_ok <- bt_ok & v[, "rho_ref"] != 0
  kr <- (v[kr_ok, "delta_ref"] / v[kr_ok, "beta_t"]) / v[kr_ok, "rho_ref"]^2
  row$kappa_ref <- pre$est$kappa_ref; row$kappa_ref_lo <- q7(kr, 0.025); row$kappa_ref_hi <- q7(kr, 0.975)
  rel_ok <- kr_ok & v[, "rho"] != 0 & v[, "delta_ref"] != 0
  krel <- (v[rel_ok, "p"] / v[rel_ok, "rho"]^2) / ((v[rel_ok, "delta_ref"] / v[rel_ok, "beta_t"]) / v[rel_ok, "rho_ref"]^2)
  row$kappa_rel <- pre$est$kappa_rel; row$kappa_rel_lo <- q7(krel, 0.025); row$kappa_rel_hi <- q7(krel, 0.975)
  row$var_beta_t <- var(v[, "beta_t"]); row$var_delta <- var(v[, "delta"])
  row$p_reportable <- row$beta_t_hi < 0
  rows[[cid]] <- row; boot[[cid]] <- cbind(out, valid = valid)
}

# ---- 合并（接口 3.4） ----
pool_ids <- names(pre_all)[vapply(names(pre_all), function(c) isTRUE(rows[[c]]$in_pool) && rows[[c]]$status == "ok", TRUE)]
P_FIELDS <- c("k", "mu_t", "mu_t_knha_lo", "mu_t_knha_hi", "mu_t_adhoc_lo", "mu_t_adhoc_hi", "mu_t_wald_lo", "mu_t_wald_hi", "tau2_t", "q_t", "q_p_t", "i2_t", "delta_pooled", "delta_pooled_lo",
              "delta_pooled_hi", "beta_a_pooled", "beta_a_pooled_lo", "beta_a_pooled_hi", "p_pooled", "p_pooled_lo", "p_pooled_hi",
              "p_pooled_sepw", "mu_delta", "mu_delta_knha_lo", "mu_delta_knha_hi", "mu_delta_adhoc_lo", "mu_delta_adhoc_hi", "tau2_delta", "q_delta", "q_p_delta", "i2_delta",
              "heterogeneity_present", "n_void_joint", "n_p_inf_joint", "pooled_p_reportable", "p_pooled_ustar", "rho2_pooled",
              "rho2_pooled_lo", "rho2_pooled_hi", "kappa_pooled", "kappa_pooled_lo", "kappa_pooled_hi", "p_ref_pooled",
              "kappa_ref_pooled", "kappa_ref_pooled_lo", "kappa_ref_pooled_hi", "kappa_rel_pooled", "kappa_rel_pooled_lo",
              "kappa_rel_pooled_hi", "n_kappa_na_joint",
              "null_q95", "null_frac_ge_obs", "null_obs_above_95")
pooled <- setNames(as.list(rep(NA, length(P_FIELDS))), P_FIELDS); pooled$k <- length(pool_ids)
null_tab <- data.frame(set_index = integer(), delta_pooled = numeric(), p_null = numeric())
strata <- NULL; rs_used <- NULL; notes <- character(0)
w <- NULL
if (length(pool_ids) >= 2) {
  bt <- sapply(rows[pool_ids], `[[`, "beta_t"); vbt <- sapply(rows[pool_ids], `[[`, "var_beta_t")
  dl <- sapply(rows[pool_ids], `[[`, "delta"); vdl <- sapply(rows[pool_ids], `[[`, "var_delta")
  mt <- rma(yi = bt, vi = vbt, method = "REML", control = REML_CTRL)
  # 接口 0.2.14 第 3.4 节：门槛用普通 Knapp-Hartung（knha）；adhoc 与 Wald（REML 默认）区间一并写出，只作描述
  mtk <- rma(yi = bt, vi = vbt, method = "REML", test = "knha", control = REML_CTRL)
  mta <- rma(yi = bt, vi = vbt, method = "REML", test = "adhoc", control = REML_CTRL)
  md <- rma(yi = dl, vi = vdl, method = "REML", control = REML_CTRL)
  mdk <- rma(yi = dl, vi = vdl, method = "REML", test = "knha", control = REML_CTRL)
  mda <- rma(yi = dl, vi = vdl, method = "REML", test = "adhoc", control = REML_CTRL)
  w <- 1 / (vbt + mt$tau2)
  mu_t <- as.numeric(mt$b)
  dp <- sum(w * dl) / sum(w)
  pooled[c("mu_t", "mu_t_knha_lo", "mu_t_knha_hi", "mu_t_adhoc_lo", "mu_t_adhoc_hi", "mu_t_wald_lo", "mu_t_wald_hi", "tau2_t", "q_t", "q_p_t", "i2_t")] <-
    list(mu_t, mtk$ci.lb, mtk$ci.ub, mta$ci.lb, mta$ci.ub, mt$ci.lb, mt$ci.ub, mt$tau2, mt$QE, mt$QEp, mt$I2)
  pooled[c("delta_pooled", "beta_a_pooled", "p_pooled")] <- list(dp, mu_t - dp, dp / mu_t)
  pooled[c("mu_delta", "mu_delta_knha_lo", "mu_delta_knha_hi", "mu_delta_adhoc_lo", "mu_delta_adhoc_hi", "tau2_delta", "q_delta", "q_p_delta", "i2_delta")] <-
    list(as.numeric(md$b), mdk$ci.lb, mdk$ci.ub, mda$ci.lb, mda$ci.ub, md$tau2, md$QE, md$QEp, md$I2)
  pooled$p_pooled_sepw <- as.numeric(md$b) / mu_t
  pooled$heterogeneity_present <- mt$tau2 > 0 || md$tau2 > 0
  pooled$pooled_p_reportable <- mtk$ci.ub < 0  # 0.2.14 起按 knha（此前 adhoc）
  BT <- sapply(boot[pool_ids], function(o) o[, "beta_t"]); DL <- sapply(boot[pool_ids], function(o) o[, "delta"])
  VA <- sapply(boot[pool_ids], function(o) o[, "valid"] == 1)
  ok <- apply(VA, 1, all)
  pooled$n_void_joint <- sum(!ok)
  if (pooled$n_void_joint > max_void * n_boot) bulk_fail(NODE, "联合自助法作废 %d 轮，超过 max_void_frac × n_boot", pooled$n_void_joint)
  bts <- as.vector(BT[ok, , drop = FALSE] %*% w) / sum(w); dls <- as.vector(DL[ok, , drop = FALSE] %*% w) / sum(w)
  bas <- bts - dls
  pooled$n_p_inf_joint <- sum(bts == 0)
  ps <- dls[bts != 0] / bts[bts != 0]
  pooled[c("delta_pooled_lo", "delta_pooled_hi")] <- list(q7(dls, 0.025), q7(dls, 0.975))
  pooled[c("beta_a_pooled_lo", "beta_a_pooled_hi")] <- list(q7(bas, 0.025), q7(bas, 0.975))
  pooled[c("p_pooled_lo", "p_pooled_hi")] <- list(q7(ps, 0.025), q7(ps, 0.975))
  # 合并 ρ² 与 κ（接口 0.2.2 第 3.4 节，同一套 w）
  rh <- sapply(rows[pool_ids], `[[`, "rho")
  pooled$rho2_pooled <- sum(w * rh^2) / sum(w)
  pooled$kappa_pooled <- if (pooled$rho2_pooled > 0) pooled$p_pooled / pooled$rho2_pooled else NA
  RH <- sapply(boot[pool_ids], function(o) o[, "rho"])
  r2s <- as.vector((RH[ok, , drop = FALSE]^2) %*% w) / sum(w)
  kok <- bts != 0 & r2s != 0
  ks <- (dls[kok] / bts[kok]) / r2s[kok]
  pooled[c("rho2_pooled_lo", "rho2_pooled_hi")] <- list(q7(r2s, 0.025), q7(r2s, 0.975))
  pooled[c("kappa_pooled_lo", "kappa_pooled_hi")] <- list(q7(ks, 0.025), q7(ks, 0.975))
  # 参照（接口 0.2.5 第 3.4 节，同一套 w）
  drf <- sapply(rows[pool_ids], `[[`, "delta_ref_main"); rhr <- sapply(rows[pool_ids], `[[`, "rho_ref")
  pooled$p_ref_pooled <- (sum(w * drf) / sum(w)) / mu_t
  rr2 <- sum(w * rhr^2) / sum(w)
  pooled$kappa_ref_pooled <- if (rr2 > 0) pooled$p_ref_pooled / rr2 else NA
  pooled$kappa_rel_pooled <- if (!is.na(pooled$kappa_pooled) && !is.na(pooled$kappa_ref_pooled) && pooled$kappa_ref_pooled != 0)
    pooled$kappa_pooled / pooled$kappa_ref_pooled else NA
  DR <- sapply(boot[pool_ids], function(o) o[, "delta_ref"]); RR <- sapply(boot[pool_ids], function(o) o[, "rho_ref"])
  drs <- as.vector(DR[ok, , drop = FALSE] %*% w) / sum(w)
  rr2s <- as.vector((RR[ok, , drop = FALSE]^2) %*% w) / sum(w)
  krok <- bts != 0 & rr2s != 0
  krs <- (drs[krok] / bts[krok]) / rr2s[krok]
  relok <- kok & krok & drs != 0
  krels <- ((dls[relok] / bts[relok]) / r2s[relok]) / ((drs[relok] / bts[relok]) / rr2s[relok])
  pooled$n_kappa_na_joint <- sum(!relok)
  pooled[c("kappa_ref_pooled_lo", "kappa_ref_pooled_hi")] <- list(q7(krs, 0.025), q7(krs, 0.975))
  pooled[c("kappa_rel_pooled_lo", "kappa_rel_pooled_hi")] <- list(q7(krels, 0.025), q7(krels, 0.975))
} else notes <- c(notes, sprintf("进合并的队列只有 %d 个，不合并", length(pool_ids)))

# ---- 零分布（接口 3.6） ----
delta_with <- function(cid, up, dn) {  # 随机集或限制到 U* 的真实签名：Y、纤维分数固定为主分析值，只重算 D
  p <- pre_all[[cid]]
  dr <- simpleScore(p$ranks, upSet = up, downSet = dn, centerScore = TRUE, knownDirection = TRUE)$TotalScore
  e <- estimate(p, rep(1, length(p$g)), d_raw = dr, y_fixed = p$est$y, fiber_fixed = p$est$fiber, with_ref = FALSE)
  if (is.null(e)) bulk_fail(NODE, "零分布：%s 上不可估计", cid)
  e$delta
}
if (do_null && !is.null(w)) {
  Ustar <- int_order(setdiff(Reduce(intersect, lapply(pre_all[pool_ids], `[[`, "U")), excl))
  e_mat <- sapply(pre_all[pool_ids], function(p) { mu <- rowMeans(p$E[Ustar, , drop = FALSE]); rank(mu, ties.method = "average") / length(Ustar) })
  ev <- rowMeans(e_mat); names(ev) <- Ustar
  br <- quantile(ev, probs = seq(0, 1, 0.1), type = 7, names = FALSE)
  if (anyDuplicated(br)) bulk_fail(NODE, "十分位断点重复，不能分层")
  dec <- as.integer(cut(ev, breaks = br, include.lowest = TRUE, right = TRUE, labels = 1:10))
  strata <- data.frame(entrez = Ustar, e = ev, decile = dec, stringsAsFactors = FALSE)
  lay <- setNames(dec, Ustar)
  up_r <- up_all[up_all %in% Ustar]; dn_r <- dn_all[dn_all %in% Ustar]
  # 观测值的可比版本
  d_ustar <- vapply(pool_ids, function(cid) delta_with(cid, up_r, dn_r), 0)
  pooled$p_pooled_ustar <- (sum(w * d_ustar) / sum(w)) / pooled$mu_t
  sets <- list()
  if (!is.null(opt$random_sets)) {
    rs_in <- read_tsv_strict(opt$random_sets, NODE, c("set_index", "direction", "rank", "entrez"))
    if (!all(grepl("^[1-9][0-9]*$", rs_in$set_index))) bulk_fail(NODE, "random_sets 的 set_index 须为正整数")
    if (!all(rs_in$direction %in% c("up", "down"))) bulk_fail(NODE, "random_sets 的 direction 只能是 up 或 down")
    if (!all(grepl("^[1-9][0-9]*$", rs_in$rank)) || anyDuplicated(paste(rs_in$set_index, rs_in$direction, rs_in$rank)))
      bulk_fail(NODE, "random_sets 的 rank 须为正整数，且同组同方向内不重复")
    ids <- sort(unique(as.integer(rs_in$set_index)))
    if (!length(ids) || !identical(ids, seq_along(ids))) bulk_fail(NODE, "random_sets 的 set_index 须为 1..n")
    if (n_null > 0 && length(ids) != n_null) bulk_fail(NODE, "random_sets 的组数与 n_null 不符")
    n_null <- length(ids)
    for (k in ids) {
      x <- rs_in[as.integer(rs_in$set_index) == k, ]
      su <- x$entrez[x$direction == "up"][order(as.numeric(x$rank[x$direction == "up"]))]
      sd_ <- x$entrez[x$direction == "down"][order(as.numeric(x$rank[x$direction == "down"]))]
      if (length(su) != length(up_r) || length(sd_) != length(dn_r)) bulk_fail(NODE, "random_sets 第 %d 组的基因数不符", k)
      allg <- c(su, sd_)
      if (anyDuplicated(allg) || !all(allg %in% Ustar)) bulk_fail(NODE, "random_sets 第 %d 组有重复或不在 U* 中的基因", k)
      sets[[k]] <- list(k = k, up = su, down = sd_)
    }
  } else {
    seed_all(seed_null)
    pools <- lapply(split(Ustar, lay[Ustar]), int_order)
    for (k in seq_len(n_null)) {
      used <- character(0); st_ <- list(up = character(0), down = character(0))
      for (dr in c("up", "down")) for (gname in if (dr == "up") up_r else dn_r) {
        pool <- setdiff(pools[[as.character(lay[[gname]])]], used)
        if (!length(pool)) bulk_fail(NODE, "零分布的第 %d 层抽空", lay[[gname]])
        pick <- pool[sample.int(length(pool), 1)]
        used <- c(used, pick); st_[[dr]] <- c(st_[[dr]], pick)
      }
      sets[[k]] <- list(k = k, up = st_$up, down = st_$down)
    }
  }
  rs_used <- do.call(rbind, lapply(sets, function(x) rbind(
    # rank 取所匹配的真实签名基因的 rank（3.9 第 4 条）：第 j 个抽中的基因对应 up_r（dn_r）的第 j 个，签名基因不全在 U* 时会跳号
    data.frame(set_index = x$k, direction = "up", rank = unname(sig_rank[paste("up", up_r)]), entrez = x$up, stringsAsFactors = FALSE),
    data.frame(set_index = x$k, direction = "down", rank = unname(sig_rank[paste("down", dn_r)]), entrez = x$down, stringsAsFactors = FALSE))))
  dn_null <- vapply(sets, function(x) { di <- vapply(pool_ids, function(cid) delta_with(cid, x$up, x$down), 0); sum(w * di) / sum(w) }, 0)
  null_tab <- data.frame(set_index = seq_along(sets), delta_pooled = dn_null, p_null = dn_null / pooled$mu_t)
  pooled$null_q95 <- q7(null_tab$p_null, 0.95)
  pooled$null_frac_ge_obs <- mean(null_tab$p_null >= pooled$p_pooled_ustar)
  pooled$null_obs_above_95 <- pooled$p_pooled_ustar > pooled$null_q95
} else if (do_null) notes <- c(notes, "进合并的队列少于 2 个，不做零分布")

# ---- 输出（接口 3.8） ----
od <- file.path(opt$outdir, "b3")
gv <- function(r, k) if (is.null(r[[k]])) NA else r[[k]]
EST <- c("beta_t", "beta_a", "delta", "p", "rho", "kappa", "p_ref", "rho_ref", "kappa_ref", "kappa_rel")
ct <- do.call(rbind, lapply(rows, function(r) {
  head <- list(cohort_id = r$cohort_id, n_case = fmt_int(r$n_case), n_control = fmt_int(r$n_control),
    covariates = ifelse(is.na(r$covariates), "NA", r$covariates), n_universe = fmt_int(r$n_universe),
    n_rank_universe = fmt_int(r$n_rank_universe), cov_up = fmt_num(r$cov_up), cov_down = fmt_num(r$cov_down),
    cov_outcome = fmt_num(r$cov_outcome), cov_fiber_slow = fmt_num(r$cov_fiber_slow), cov_fiber_fast = fmt_num(r$cov_fiber_fast),
    status = r$status, status_detail = ifelse(is.na(r$status_detail), "NA", r$status_detail))
  est <- setNames(lapply(EST, function(k) fmt_num(gv(r, k))), EST)
  ci <- unlist(lapply(EST, function(k) setNames(list(fmt_num(gv(r, paste0(k, "_lo"))), fmt_num(gv(r, paste0(k, "_hi")))),
                                                c(paste0(k, "_lo"), paste0(k, "_hi")))), recursive = FALSE)
  tail <- list(cov_ref = fmt_num(r$cov_ref), var_beta_t = fmt_num(gv(r, "var_beta_t")), var_delta = fmt_num(gv(r, "var_delta")),
               n_void = fmt_int(gv(r, "n_void")), n_p_inf = fmt_int(gv(r, "n_p_inf")), p_reportable = fmt_bool(gv(r, "p_reportable")))
  as.data.frame(c(head, est, ci, tail), stringsAsFactors = FALSE)
}))
write_tsv_chr(ct[radix_order(ct$cohort_id), ], file.path(od, "cohorts.tsv"))
int_fields <- c("k", "n_void_joint", "n_p_inf_joint", "n_kappa_na_joint")
pf <- lapply(P_FIELDS, function(f) { v <- pooled[[f]]; if (is.na(v)) "NA" else if (is.logical(v)) fmt_bool(v) else if (f %in% int_fields) fmt_int(v) else fmt_num(v) })
names(pf) <- P_FIELDS
pf$signature_main <- fmt_bool(sig_main)
write_tsv_chr(as.data.frame(pf, stringsAsFactors = FALSE), file.path(od, "pooled.tsv"))
nt_o <- null_tab[order(null_tab$set_index), ]
write_tsv_chr(data.frame(set_index = fmt_int(nt_o$set_index), delta_pooled = fmt_num(nt_o$delta_pooled),
                         p_null = fmt_num(nt_o$p_null), stringsAsFactors = FALSE),
              file.path(od, "null.tsv"))
if (!is.null(strata)) {
  st <- strata[order(as.numeric(strata$entrez)), ]
  write_tsv_chr(data.frame(entrez = st$entrez, e = fmt_num(st$e), decile = fmt_int(st$decile), stringsAsFactors = FALSE),
                file.path(od, "null_strata.tsv"))
}
if (!is.null(rs_used) && is.null(opt$random_sets)) {
  ro <- rs_used[order(rs_used$set_index, rs_used$direction, rs_used$rank, method = "radix"), ]
  write_tsv_chr(data.frame(set_index = fmt_int(ro$set_index), direction = ro$direction,
                           rank = fmt_int(ro$rank), entrez = ro$entrez, stringsAsFactors = FALSE), file.path(od, "random_sets.tsv"))
}
if (is.null(ri)) {
  rio <- do.call(rbind, lapply(names(ri_out), function(cid) {
    sid <- groups[[cid]]$sample_id
    do.call(rbind, lapply(seq_along(ri_out[[cid]]), function(b) { m <- ri_out[[cid]][[b]]; k <- which(m > 0)
      data.frame(cohort_id = cid, round = b, sample_id = sid[k], times = m[k], stringsAsFactors = FALSE) }))
  }))
  if (is.null(rio)) rio <- data.frame(cohort_id = character(), round = integer(), sample_id = character(), times = integer())
  rio <- rio[order(rio$cohort_id, rio$round, rio$sample_id, method = "radix"), ]
  write_tsv_chr(data.frame(cohort_id = rio$cohort_id, round = fmt_int(rio$round), sample_id = rio$sample_id,
                           times = fmt_int(rio$times), stringsAsFactors = FALSE), file.path(od, "resample_index.tsv"))
}
for (cid in names(universes)) write_tsv_chr(data.frame(entrez = int_order(universes[[cid]]), stringsAsFactors = FALSE),
                                            file.path(od, "universe", paste0(cid, ".tsv")))
for (cid in names(pre_all)) {
  p <- pre_all[[cid]]; e <- p$est
  sc <- data.frame(sample_id = p$sample_id, g = fmt_int(p$g), y = fmt_num(e$y), m = fmt_num(e$m), d_raw = fmt_num(p$d_raw), d = fmt_num(e$d),
                   fiber = if (use_fiber) fmt_num(e$fiber) else "NA", stringsAsFactors = FALSE)
  write_tsv_chr(sc[radix_order(sc$sample_id), ], file.path(od, "scores", paste0(cid, ".tsv")))
  o <- boot[[cid]]
  write_tsv_chr(data.frame(round = fmt_int(seq_len(nrow(o))), valid = fmt_bool(o[, "valid"] == 1), beta_t = fmt_num(o[, "beta_t"]),
                           beta_a = fmt_num(o[, "beta_a"]), delta = fmt_num(o[, "delta"]), p = fmt_num(o[, "p"]), rho = fmt_num(o[, "rho"]),
                           delta_ref = fmt_num(o[, "delta_ref"]), rho_ref = fmt_num(o[, "rho_ref"]),
                           stringsAsFactors = FALSE),
                file.path(od, "boot", paste0(cid, ".tsv")))
}
result <- if (length(pre_all)) "success" else "not_applicable"
reason <- if (length(pre_all)) sprintf("算出点估计的队列 %d 个，进合并 %d 个%s", length(pre_all), length(pool_ids),
                                       if (length(notes)) paste0("；", paste(notes, collapse = "；")) else "") else if (sig_empty) "上游签名为空" else "全部队列覆盖率不足"
write_json_atomic(list(type = "module_status", node = "B3", result = result, reason = reason,
                       signature_version = opt$sig_version, signature_main = sig_main, fiber_covariate = use_fiber),
                  file.path(opt$outdir, "status", "b3_status.json"))
