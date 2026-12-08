#!/usr/bin/env python3
"""bulk 的输入解析程序（接口 INTERFACE.md 0.2.18；tools/contracts.md“事实绑定与输入解析程序 0.2.0”）。

只读、只用标准库。准入以 `<解释器> -I -S -B -X pycache_prefix=<空目录> bulk_resolve.py --json --parameters -` 运行：
参数对象从标准输入读入，工作目录为任务根，路径参数都是任务根内的规范相对路径。输出一行 JSON（input-resolution 0.1.0）。
退出码 0 ↔ valid ↔ 没有错误；1 ↔ 有错误。

按参数判断是哪个节点（各节点的参数集合互不相同）：
  B1：expr_datasets、samples → 端口 expr_datasets、samples（表）与 expr_files（多份产物：按 expr_datasets 展开）
  B2：b1_root、contrasts、exclusion → 端口 b1_bundle（目录）、contrasts、exclusion；main_signature 为 true 时核对配对与肌肉
  B3：b1_root、signature、gene_sets、cohorts、exclusion、可选 resample_index、random_sets
  B4：b1_root、signature、exclusion、measures、calib_groups
表按字面读（UTF-8、制表符分隔、不解释引号，NA 为字符串），与流程的 R 读法相同。表行交给准入做事实绑定；
这里只做接口写明由解析程序做的核对：路径规则与文件存在（1.1）、main_signature 的两条拦截（2.1）、表结构，
以及准入时的人数核对（0.2.17，公共工具第 10 条）：B2、B3 从 b1_root 下各数据集的 samples.tsv 按表中这一行的定义列数出人数，
与表中的 n_units（B2，paired 与 two_group 都核对）、n_case 与 n_control（B3）比对，不等即拒。数法与 b2_signature.R、
b3_explain.R 相同（接口 2.2、3.2）；表中的 subset 列（0.2.17）须存在但不解释，带子集标签的行按这一行写的定义列数，即按子集的定义数。
另做“每人一个样本”的核对（0.2.18，异常情况模拟 P1-1；接口 2.1、2.2、3.10）：B3 按 cohorts 的 one_sample_per_subject 与
subject_aggregation 两列和 B1 输出的 subject_id 取舍，B2 two_group 拒绝同一受试者的多份样本，B4 按 calib_groups 的
subject_aggregation 取舍，B1 核对 samples 的 exclude_reason；错误码 subject_unit。
"""
import json
import os
import sys

RESOLVER = "bulk_resolve"
INTERFACE = "0.2.19"
MAIN_TISSUES = {"vastus_lateralis", "quadriceps"}
TABLES = {  # 端口 → 必需列（接口第 1–4 节）；contrasts、cohorts 的 subset 列（0.2.17）只供准入的事实绑定，流程不读，但契约声明了
    "expr_datasets": ["dataset_id", "gse", "platform_kind", "expr_path", "expr_format", "value_transform", "feature_id_type",
                      "annotation_path", "annotation_mode", "annotation_entrez_col", "annotation_symbol_col", "annotation_assignment_col"],
    "samples": ["dataset_id", "sample_id", "matrix_column", "include", "subject_id", "subject_status", "group", "timepoint", "arm",
                "age", "sex", "tech_rep_of"],
    "contrasts": ["dataset_id", "subset", "level_ref", "level_test", "by", "arm_filter", "n_units", "pairing", "tissue"],
    "exclusion": ["entrez"],
    "gene_sets": ["set_name", "entrez"],
    "cohorts": ["cohort_id", "subset", "case_level", "control_level", "covariates", "in_pool", "n_case", "n_control",
                "one_sample_per_subject", "subject_aggregation"],
    "measures": ["dataset_id", "measure", "flip", "primary"],
    "calib_groups": ["dataset_id", "group"],
    "signature": ["version", "direction", "entrez", "rank", "z_meta"],
    "resample_index": ["cohort_id", "round", "sample_id", "times"],
    "random_sets": ["set_index", "direction", "rank", "entrez"],
}
NODES = {  # 节点 → （参数→端口，必须给出的参数）
    "B1": ({"expr_datasets": "expr_datasets", "samples": "samples"}, {"expr_datasets", "samples"}),
    "B2": ({"b1_root": "b1_bundle", "contrasts": "contrasts", "exclusion": "exclusion"}, {"b1_root", "contrasts", "exclusion"}),
    "B3": ({"b1_root": "b1_bundle", "signature": "signature", "gene_sets": "gene_sets", "cohorts": "cohorts", "exclusion": "exclusion",
            "resample_index": "resample_index", "random_sets": "random_sets"}, {"b1_root", "signature", "gene_sets", "cohorts", "exclusion"}),
    "B4": ({"b1_root": "b1_bundle", "signature": "signature", "exclusion": "exclusion", "measures": "measures",
            "calib_groups": "calib_groups"}, {"b1_root", "signature", "exclusion", "measures", "calib_groups"}),
}


class Res:
    def __init__(self):
        self.errors = []

    def err(self, code, where, message):
        self.errors.append({"code": code, "where": where, "message": message})


def rel_ok(rel):
    """规范相对路径：非空、不以 / 开头、没有空段、. 段或 .. 段，不含控制字符与反斜杠。"""
    if not isinstance(rel, str) or not rel or rel.startswith("/") or "\\" in rel:
        return False
    if any(ord(c) < 32 or ord(c) == 127 for c in rel):
        return False
    return all(p not in ("", ".", "..") for p in rel.split("/"))


def no_symlink(path):
    """路径各级都不是符号链接（从任务根往下逐级查）。"""
    cur = ""
    for part in path.split("/"):
        cur = part if not cur else cur + "/" + part
        if os.path.islink(cur):
            return False
    return True


def read_table(res, port, rel, required=None, where=None):
    """按字面读 TSV：UTF-8，首行列名不重复，每行字段数与表头相同；不解释引号。required 缺省为该端口的必需列。"""
    where = where or f"/ports/{port}"
    port = port or rel  # 报错里的表名：端口名，或（B1 输出的 samples.tsv）路径
    try:
        with open(rel, "rb") as f:
            raw = f.read()
        text = raw.decode("utf-8")
    except (OSError, UnicodeDecodeError) as e:
        res.err("table_read", where, f"{port} 表读不出：{e}")
        return None
    if text.startswith("﻿"):
        res.err("table_read", where, f"{port} 表以 BOM 开头"); return None
    lines = [ln[:-1] if ln.endswith("\r") else ln for ln in text.split("\n")]
    lines = [ln for ln in lines if ln != ""]
    if not lines:
        res.err("table_read", where, f"{port} 表是空文件"); return None
    cols = lines[0].split("\t")
    if len(set(cols)) != len(cols):
        res.err("table_read", where, f"{port} 表列名重复"); return None
    miss = [c for c in (TABLES[port] if required is None else required) if c not in cols]
    if miss:
        res.err("table_columns", where, f"{port} 表缺少列：{', '.join(miss)}"); return None
    rows = []
    for i, ln in enumerate(lines[1:], start=2):
        parts = ln.split("\t")
        if len(parts) != len(cols):
            res.err("table_read", where, f"{port} 表第 {i} 行字段数 {len(parts)} 与表头 {len(cols)} 不同"); return None
        rows.append(dict(zip(cols, parts)))
    return {"columns": cols, "rows": rows}


def file_entry(res, port, rel):
    if not rel_ok(rel):
        res.err("path_rule", f"/ports/{port}", f"{port} 的路径不是任务根内的规范相对路径：{rel!r}"); return None
    if not os.path.isfile(rel):
        res.err("missing_file", f"/ports/{port}", f"{port} 的文件不存在：{rel}"); return None
    if not no_symlink(rel):
        res.err("path_rule", f"/ports/{port}", f"{port} 的路径经过符号链接：{rel}"); return None
    return {"path": rel}


def dir_files(res, port, rel):
    """目录产物（B1 输出 b1/）：列出其下全部普通文件（不经符号链接），按路径排序。"""
    if not rel_ok(rel) or not os.path.isdir(rel) or not no_symlink(rel):
        res.err("path_rule", f"/ports/{port}", f"{port} 须为任务根内、不经符号链接的目录：{rel!r}"); return []
    out = []
    for dirpath, dirnames, filenames in os.walk(rel, followlinks=False):
        for d in list(dirnames):
            if os.path.islink(os.path.join(dirpath, d)):
                res.err("path_rule", f"/ports/{port}", f"{port} 目录内有符号链接：{os.path.join(dirpath, d)}")
                dirnames.remove(d)
        for fn in filenames:
            p = os.path.join(dirpath, fn)
            if os.path.islink(p) or not os.path.isfile(p):
                res.err("path_rule", f"/ports/{port}", f"{port} 目录内有符号链接或特殊文件：{p}"); continue
            out.append({"path": p.replace(os.sep, "/")})
    return sorted(out, key=lambda x: x["path"])


def expand_expr_files(res, table, table_rel):
    """B1：按 expr_datasets 展开 expr_files（接口 0.2.11 第 1.1 节：路径相对表所在目录，不得越出）。"""
    base = os.path.dirname(table_rel)
    files, by_dataset, seen = [], {}, {}
    ids = [r["dataset_id"] for r in table["rows"]]
    if len(set(ids)) != len(ids):
        res.err("table_key", "/ports/expr_datasets", "expr_datasets 的 dataset_id 重复")
    for i, row in enumerate(table["rows"]):
        did = row["dataset_id"]
        rels = [p for p in row["expr_path"].split(";")]
        if row["annotation_path"] != "NA":
            rels.append(row["annotation_path"])
        for rel in rels:
            where = f"/ports/expr_datasets/rows/{i}"
            if not rel_ok(rel):
                res.err("path_rule", where, f"数据集 {did} 的路径不合法（须相对 expr_datasets 表所在目录、不得越出）：{rel!r}"); continue
            full = rel if not base else base + "/" + rel
            if not os.path.isfile(full):
                res.err("missing_file", where, f"数据集 {did} 的文件不存在：{rel}"); continue
            if not no_symlink(full):
                res.err("path_rule", where, f"数据集 {did} 的路径经过符号链接：{rel}"); continue
            if full in seen:
                res.err("shared_file", where, f"数据集 {did} 与 {seen[full]} 引用同一份文件：{rel}"); continue
            seen[full] = did
            files.append({"path": full, "rel": rel, "dataset_id": did})
            by_dataset.setdefault(did, []).append(rel)
    sources = {"base": base, "files": [f["rel"] for f in files], "paths": [f["path"] for f in files],
               "by_dataset": {k: sorted(v) for k, v in by_dataset.items()}}
    return files, sources


B1_SAMPLE_COLS = {"B2": ["sample_id", "subject_id", "group", "timepoint", "arm", "tech_rep_of"],
                  "B3": ["sample_id", "subject_id", "group", "tech_rep_of"],
                  "B4": ["sample_id", "subject_id", "group", "tech_rep_of"]}
SUBJECT_FLAGS = ("true", "false")  # 输入登记布尔值，表中写 true、false，不分大小写（接口 3.10 第 1 条；准入的事实绑定同样不分大小写，正式通道异常处理第 14 条）
AGGREGATION = ("NA", "b1_samples_table")
DUP_REASON = "同一受试者的重复样本"  # samples 的可选列 exclude_reason（接口 0.2.18 第 1.2 节、3.10 第 1 条）


def check_b1_exclusions(res, table):
    """B1：samples 的可选列 exclude_reason（0.2.18）。纳入的行须为 NA；写“同一受试者的重复样本”的不纳入行，subject_id 须是
    同一数据集某个纳入样本的受试者。与 b1_read.R 的运行时核对相同。没有这一列时不核对。"""
    if "exclude_reason" not in table["columns"]:
        return
    kept = {}
    for r in table["rows"]:
        if r["include"] == "true" and r["subject_id"] != "NA":
            kept.setdefault(r["dataset_id"], set()).add(r["subject_id"])
    for i, r in enumerate(table["rows"]):
        where, reason = f"/ports/samples/rows/{i}", r["exclude_reason"]
        if r["include"] == "true" and reason != "NA":
            res.err("subject_unit", where, f"样本 {r['sample_id']} 纳入（include 为 true），exclude_reason 须为 NA，实际 {reason!r}（接口 1.2）")
        elif r["include"] != "true" and reason == DUP_REASON and r["subject_id"] not in kept.get(r["dataset_id"], set()):
            res.err("subject_unit", where, f"样本 {r['sample_id']} 的 exclude_reason 写同一受试者的重复样本，但 subject_id {r['subject_id']!r} "
                                           f"不是数据集 {r['dataset_id']} 任何纳入样本的受试者（接口 1.2）")


def declared_count(text):
    """表中的人数按 R 的 as.numeric 读：能读成有限数值的返回数值，NA 或读不成的返回 None（流程同样当作不等）。"""
    try:
        x = float(text)
    except ValueError:
        return None
    return x if x == x and x not in (float("inf"), float("-inf")) else None


def b1_samples(res, b1_root, did, node, where):
    """b1_root/<dataset_id>/samples.tsv（B1 的输出：保留的样本），去掉 tech_rep_of 不为 NA 的行，与 R 脚本相同。"""
    rel = f"{b1_root}/{did}/samples.tsv"
    if not rel_ok(rel) or not os.path.isfile(rel) or not no_symlink(rel):
        res.err("unit_count", where, f"数据集 {did} 在 b1_root 下没有 B1 输出的 samples.tsv，数不出人数：{rel}")
        return None
    t = read_table(res, None, rel, required=B1_SAMPLE_COLS[node], where=where)
    if t is None:
        return None
    return [r for r in t["rows"] if r["tech_rep_of"] == "NA"]


def check_b2_units(res, params, table):
    """B2：按 arm_filter、by、level_ref 与 level_test 取样本（接口 2.2 第 1 步）；paired 数两个水平各恰有一个样本的受试者，
    two_group 数保留的样本，与 n_units 比对。design 不是 paired、two_group 时数不出人数，按参数错误拒绝。"""
    design = params.get("design")
    if design not in ("paired", "two_group"):
        res.err("parameters", "/params/design", f"design 须为 paired 或 two_group（据此数 n_units），实际 {design!r}")
        return
    for i, row in enumerate(table["rows"]):
        did, where = row["dataset_id"], f"/ports/contrasts/rows/{i}"
        sm = b1_samples(res, params["b1_root"], did, "B2", where)
        if sm is None:
            continue
        by = row["by"]
        if by not in ("timepoint", "group"):
            res.err("unit_count", where, f"数据集 {did} 的 by 为 {by!r}，不是 timepoint 或 group，数不出人数"); continue
        if row["arm_filter"] != "NA":
            sm = [s for s in sm if s["arm"] != "NA" and s["arm"] == row["arm_filter"]]
        levels = (row["level_ref"], row["level_test"])
        sm = [s for s in sm if s[by] != "NA" and s[by] in levels]
        if design == "paired":
            has = [s for s in sm if s["subject_id"] != "NA"]
            keys = [(s["subject_id"], s[by]) for s in has]
            if len(set(keys)) != len(keys):
                res.err("unit_count", where, f"数据集 {did}：同一受试者同一水平多于一个样本（接口 2.2 第 2 步），数不出成对人数"); continue
            ref = {s["subject_id"] for s in has if s[by] == levels[0]}
            test = {s["subject_id"] for s in has if s[by] == levels[1]}
            actual, what = len(ref & test), "成对受试者"
        else:
            # 0.2.18（接口 2.2 第 3 步，）：两组比较把每个样本当一个独立个体，同一受试者的多份样本不能都进来
            dup = duplicated_subjects(sm)
            if dup:
                res.err("subject_unit", where, f"数据集 {did}（two_group）：保留的样本里同一 subject_id 出现多于一次（{dup}），"
                                               "两组比较会把它们当成不同个体；须在 samples 表里并成或减到每人一份（接口 2.2 第 3 步）")
                continue
            actual, what = len(sm), "样本"
        decl = declared_count(row["n_units"])
        if decl is None or decl != actual:
            res.err("unit_count", where, f"数据集 {did}（{design}）：按 arm_filter={row['arm_filter']!r}、{by} ∈ {{{levels[0]}, {levels[1]}}} "
                                         f"从 B1 输出数出{what} {actual} 个，contrasts 的 n_units 为 {row['n_units']!r}")


def duplicated_subjects(samples):
    """非 NA 的 subject_id 中出现多于一次的，按字节序列出（最多五个）；没有则返回空串。"""
    seen, dup = set(), set()
    for s in samples:
        sid = s["subject_id"]
        if sid != "NA":
            (dup if sid in seen else seen).add(sid)
    names = sorted(dup, key=lambda x: x.encode("utf-8"))
    return "、".join(names[:5]) + ("等" if len(names) > 5 else "")


def check_b3_subjects(res, cid, row, included, where):
    """B3 的每人一个样本（接口 3.10 第 2 条，0.2.18）。included 为 B1 输出里纳入这一行的样本。返回是否通过。"""
    flag, agg = row["one_sample_per_subject"], row["subject_aggregation"]
    if flag.strip().lower() not in SUBJECT_FLAGS or agg not in AGGREGATION:
        res.err("subject_unit", where, f"队列 {cid}：one_sample_per_subject 须为 true 或 false（不分大小写）、subject_aggregation 须为 NA 或 b1_samples_table，"
                                       f"实际 {flag!r}、{agg!r}（接口 3.10 第 1 条）")
        return False
    dup = duplicated_subjects(included)
    if dup:
        res.err("subject_unit", where, f"队列 {cid}：纳入样本里同一 subject_id 出现多于一次（{dup}），B3 会把它们当成不同个体；"
                                       "须在 samples 表里并成或减到每人一份（接口 3.10 第 2 条）")
        return False
    if flag.strip().lower() == "false" and agg == "NA":
        res.err("subject_unit", where, f"队列 {cid}：输入登记记为不是每人一个样本（one_sample_per_subject 为 False），计划没有声明按个体聚合"
                                       "（subject_aggregation 为 NA）；B3 只在声明了 b1_samples_table 时运行（接口 3.10 第 2 条）")
        return False
    if agg == "b1_samples_table":
        missing = sum(1 for s in included if s["subject_id"] == "NA")
        if missing:
            res.err("subject_unit", where, f"队列 {cid}：声明了按个体聚合（b1_samples_table），但有 {missing} 个纳入样本没有 subject_id，"
                                           "核对不了每人一份（接口 3.10 第 2 条）")
            return False
    return True


def check_b4_subjects(res, params, measures, groups):
    """B4（0.2.18，接口第 4 节，P1-1 定点核对 P2-3）：calib_groups 所选的样本（tech_rep_of 为 NA、group 属于该数据集的组）里，
    同一 subject_id（不计 NA）出现多于一次而没有声明 subject_aggregation=subject_cluster 即拒绝；声明了则所选样本都须有 subject_id。
    calib_groups 的 subject_aggregation 是可选列，同一数据集各行须相同。与 b4_calibrate.R 的运行时核对相同。"""
    has_col = "subject_aggregation" in groups["columns"]
    for did in sorted({r["dataset_id"] for r in measures["rows"]}, key=lambda x: x.encode("utf-8")):
        rows = [(i, r) for i, r in enumerate(groups["rows"]) if r["dataset_id"] == did]
        if not rows:
            continue  # calib_groups 没有这个数据集由流程报错
        where = f"/ports/calib_groups/rows/{rows[0][0]}"
        aggs = {r["subject_aggregation"] if has_col else "NA" for _, r in rows}
        if not aggs <= {"NA", "subject_cluster"} or len(aggs) != 1:
            res.err("subject_unit", where, f"数据集 {did}：calib_groups 的 subject_aggregation 须为 NA 或 subject_cluster、且各行相同，"
                                           f"实际 {sorted(aggs)}（接口第 4 节）")
            continue
        agg = aggs.pop()
        sm = b1_samples(res, params["b1_root"], did, "B4", where)
        if sm is None:
            continue
        levels = {r["group"] for _, r in rows}
        chosen = [s for s in sm if s["group"] in levels]
        dup = duplicated_subjects(chosen)
        if agg == "NA" and dup:
            res.err("subject_unit", where, f"数据集 {did}：B4 所选样本里同一 subject_id 出现多于一次（{dup}），没有声明 "
                                           "subject_aggregation=subject_cluster；须声明（n 按受试者计、自助法按受试者整群重抽），"
                                           "或在 samples 表里并成或减到每人一份（接口第 4 节）")
        elif agg == "subject_cluster" and any(s["subject_id"] == "NA" for s in chosen):
            res.err("subject_unit", where, f"数据集 {did}：声明了 subject_cluster，但有所选样本没有 subject_id（接口第 4 节）")


def check_b3_counts(res, params, table):
    """B3：纳入样本为 group 属于 case_level 或 control_level（分号分隔、取并集）的样本，属于 case_level 的为病例（接口 3.2），
    先核对每人一个样本（0.2.18，接口 3.10），通过后与 n_case、n_control 比对。"""
    for i, row in enumerate(table["rows"]):
        cid, where = row["cohort_id"], f"/ports/cohorts/rows/{i}"
        sm = b1_samples(res, params["b1_root"], cid, "B3", where)
        if sm is None:
            continue
        case_lv, ctrl_lv = row["case_level"].split(";"), row["control_level"].split(";")
        if not check_b3_subjects(res, cid, row, [s for s in sm if s["group"] in case_lv or s["group"] in ctrl_lv], where):
            continue
        n_case = sum(1 for s in sm if s["group"] in case_lv)
        n_ctrl = sum(1 for s in sm if s["group"] not in case_lv and s["group"] in ctrl_lv)
        dc, dn = declared_count(row["n_case"]), declared_count(row["n_control"])
        if dc is None or dn is None or dc != n_case or dn != n_ctrl:
            res.err("unit_count", where, f"队列 {cid}：按 case_level={row['case_level']!r}、control_level={row['control_level']!r} 从 B1 输出"
                                         f"数出病例 {n_case}、对照 {n_ctrl}，cohorts 的 n_case、n_control 为 {row['n_case']!r}、{row['n_control']!r}")


def main(argv):
    if argv[1:] != ["--json", "--parameters", "-"]:
        sys.stderr.write("用法：bulk_resolve.py --json --parameters -\n")
        return 2
    res = Res()
    try:
        params = json.loads(sys.stdin.read())
        if not isinstance(params, dict):
            raise ValueError("参数须为 JSON 对象")
    except ValueError as e:
        params = None
        res.err("parameters", "/params", f"参数读不出：{e}")
    node = None
    if params is not None:
        # 各节点有一个独有的参数：B1 expr_datasets、B2 contrasts、B3 cohorts、B4 measures；恰好命中一个，且该节点的必需参数都给出
        key = [n for n, k in (("B1", "expr_datasets"), ("B2", "contrasts"), ("B3", "cohorts"), ("B4", "measures")) if k in params]
        given = {k for k, v in params.items() if v not in (None, "")}
        if len(key) == 1 and NODES[key[0]][1] <= given:
            node = key[0]
        else:
            res.err("parameters", "/params", "参数不对应任何一个节点（B1–B4）的必需参数集合")
    ports, sources = {}, {"base": "", "files": [], "paths": [], "by_dataset": {}}
    tables = {}
    if node:
        mapping, need = NODES[node]
        for pname, port in mapping.items():
            value = params.get(pname)
            if value in (None, ""):
                ports[port] = {"files": [], "required": False}
                continue
            if port == "b1_bundle":
                ports[port] = {"files": dir_files(res, port, value), "required": True}
                continue
            entry = file_entry(res, port, value)
            if entry is None:
                continue
            table = read_table(res, port, value)
            ports[port] = {"files": [entry], "required": True}
            if table is not None:
                ports[port]["table"] = table
                tables[port] = (table, value)
        if node == "B1" and "expr_datasets" in tables:
            files, sources = expand_expr_files(res, *tables["expr_datasets"])
            ports["expr_files"] = {"files": files, "required": True}
        if node == "B1" and "samples" in tables:
            check_b1_exclusions(res, tables["samples"][0])
        if node == "B2" and "contrasts" in tables:
            main_sig = params.get("main_signature")
            if not isinstance(main_sig, bool):
                res.err("parameters", "/params/main_signature", "main_signature 须为布尔值")
            elif main_sig:
                for i, row in enumerate(tables["contrasts"][0]["rows"]):
                    if row["pairing"] != "documented_subject_field":
                        res.err("main_signature", f"/ports/contrasts/rows/{i}",
                                f"主签名节点只许受试者配对有出处的数据集：{row['dataset_id']} 的 pairing 为 {row['pairing']!r}（接口 2.1）")
                    if row["tissue"] not in MAIN_TISSUES:
                        res.err("main_signature", f"/ports/contrasts/rows/{i}",
                                f"主签名节点只许股外侧肌或股四头肌：{row['dataset_id']} 的 tissue 为 {row['tissue']!r}")
        # 人数核对只在 b1_root 是合规目录（dir_files 没有报错）时做；目录本身的问题已由 dir_files 报出
        b1_ok = node in ("B2", "B3", "B4") and not any(e["where"] == "/ports/b1_bundle" for e in res.errors)
        if b1_ok and node == "B2" and "contrasts" in tables:
            check_b2_units(res, params, tables["contrasts"][0])
        if b1_ok and node == "B3" and "cohorts" in tables:
            check_b3_counts(res, params, tables["cohorts"][0])
        if b1_ok and node == "B4" and "measures" in tables and "calib_groups" in tables:
            check_b4_subjects(res, params, tables["measures"][0], tables["calib_groups"][0])
    stat = list(sources["paths"])
    content = [f["path"] for p in sorted(ports) if p != "expr_files" for f in ports[p]["files"]]
    valid = not res.errors
    out = {
        "schema_version": "0.1.0", "resolver": RESOLVER, "interface_version": INTERFACE, "mode": "inputs",
        "runtime": {"executable": os.path.realpath(sys.executable), "version": "%d.%d.%d" % sys.version_info[:3],
                    "implementation": sys.implementation.name},
        "valid": valid, "errors": res.errors, "params": params,
        "ports": ports if valid else {},
        "sources": sources if valid else None,
        "panel": {"dir": "", "template": "none", "by_chr": {}, "files": [], "n_samples": 0} if valid else None,
        "fingerprint": {"content": content, "stat": stat} if valid else None,
    }
    sys.stdout.write(json.dumps(out, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n")
    return 0 if valid else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
