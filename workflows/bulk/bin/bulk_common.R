# bulk 各节点共用的读写与报错（接口规格 INTERFACE.md 0.1.0 的通用约定）。
# - 表格：制表符分隔、UTF-8、首行列名，缺失值 NA；一律按字符读入，再由调用方显式转换。
# - 输出浮点：sprintf("%.15g", x)；整数按十进制原样；逻辑值写 true、false。
# - 排序：凡“字典序”都按 C 字节序（sort(method = "radix")），不随区域设置变。

bulk_fail <- function(node, ...) {
  message(node, ": ", sprintf(...))
  quit(save = "no", status = 1)
}

read_lines_any <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, open = "rt", encoding = "UTF-8") else file(path, open = "rt", encoding = "UTF-8")
  on.exit(close(con))
  readLines(con, warn = FALSE)
}

# 严格读 TSV：首行列名不得重复；每行字段数与表头相同；不解释引号。返回全字符的 data.frame（NA 字符串转成 NA）。
read_tsv_strict <- function(path, node, required = NULL) {
  if (!file.exists(path)) bulk_fail(node, "找不到文件：%s", path)
  x <- read_lines_any(path)
  if (!length(x)) bulk_fail(node, "%s 是空文件", path)
  if (length(x) && startsWith(x[1], "﻿")) bulk_fail(node, "%s 以 BOM 开头", path)
  hdr <- strsplit(x[1], "\t", fixed = TRUE)[[1]]
  if (anyDuplicated(hdr)) bulk_fail(node, "%s 列名重复：%s", path, paste(unique(hdr[duplicated(hdr)]), collapse = ","))
  body <- x[-1]
  body <- body[nzchar(body)]
  parts <- strsplit(body, "\t", fixed = TRUE)
  # strsplit 会丢掉行尾的空字段：用计数补回
  nf <- lengths(regmatches(body, gregexpr("\t", body, fixed = TRUE))) + 1L
  bad <- which(nf != length(hdr))
  if (length(bad)) bulk_fail(node, "%s 第 %d 行字段数 %d 与表头 %d 不同", path, bad[1] + 1L, nf[bad[1]], length(hdr))
  parts <- lapply(seq_along(parts), function(i) { p <- parts[[i]]; length(p) <- nf[i]; p[is.na(p)] <- ""; p })
  # 只有表头的表（如 B2 zero_findings 时的 signature.tsv）：unlist 给 NULL，matrix 会报错，按 0 行处理
  m <- matrix(as.character(unlist(parts, use.names = FALSE)), ncol = length(hdr), byrow = TRUE)
  df <- as.data.frame(m, stringsAsFactors = FALSE)
  names(df) <- hdr
  df[] <- lapply(df, function(v) { v[v == "NA"] <- NA_character_; v })
  if (!is.null(required)) {
    miss <- setdiff(required, hdr)
    if (length(miss)) bulk_fail(node, "%s 缺少列：%s", path, paste(miss, collapse = ","))
  }
  df
}

parse_bool <- function(v, node, what) {
  ok <- v %in% c("true", "false")
  if (!all(ok)) bulk_fail(node, "%s 只能是 true 或 false，见到：%s", what, paste(unique(v[!ok]), collapse = ","))
  v == "true"
}

fmt_num <- function(x) {
  if (is.logical(x)) x <- as.numeric(x)  # 全为 NA 时 R 给的是逻辑型
  if (any(is.infinite(x) | is.nan(x))) stop("输出含 Inf 或 NaN")
  out <- sprintf("%.15g", x)  # 接口 0.2.1 第 0 节
  out[is.na(x)] <- "NA"
  out
}

fmt_int <- function(x) {
  if (is.logical(x)) x <- as.numeric(x)
  out <- formatC(x, format = "f", digits = 0, big.mark = "")
  out[is.na(x)] <- "NA"
  out
}

fmt_bool <- function(x) ifelse(is.na(x), "NA", ifelse(x, "true", "false"))

# 写 TSV：cols 为已格式化好的字符列表（命名列表或 data.frame）；先写临时文件再改名
write_tsv_chr <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  con <- file(tmp, open = "wt", encoding = "UTF-8")
  writeLines(paste(names(df), collapse = "\t"), con)
  if (nrow(df)) writeLines(do.call(paste, c(unname(as.list(df)), sep = "\t")), con)
  close(con)
  if (!isTRUE(file.rename(tmp, path))) bulk_fail("写出", "无法把 %s 改名为 %s", tmp, path)
  invisible(TRUE)
}

write_json_atomic <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  writeLines(jsonlite::toJSON(obj, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null", na = "null"), tmp)
  if (!isTRUE(file.rename(tmp, path))) bulk_fail("写出", "无法把 %s 改名为 %s", tmp, path)
  invisible(TRUE)
}

radix_order <- function(...) order(..., method = "radix")

# 版本类产物（接口 0.2.19 第 6 节；口径-版本类产物端口-v001）：本 R 进程实际附加的包（sessionInfo()$otherPkgs，即脚本 library() 的包
# 及其 Depends 带进来的包）与 R 本身的版本，按 nf-core versions.yml 的写法写一个进程块，由 VERSIONS 进程的 bulk_versions.py 汇总。
# 只记已附加的包；只加载了命名空间的依赖不记，以环境锁为准。path 为 NULL（脚本没给 --versions）时不写。
write_versions <- function(path, process) {
  if (is.null(path)) return(invisible(FALSE))
  pk <- sort(names(utils::sessionInfo()$otherPkgs), method = "radix")
  v <- vapply(pk, function(p) as.character(utils::packageVersion(p)), "")
  lines <- c(sprintf('"%s":', process), sprintf('    "R": "%s.%s"', R.version$major, R.version$minor),
             if (length(pk)) sprintf('    "%s": "%s"', pk, v))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  writeLines(lines, tmp)
  if (!isTRUE(file.rename(tmp, path))) bulk_fail("写出", "无法把 %s 改名为 %s", tmp, path)
  invisible(TRUE)
}
