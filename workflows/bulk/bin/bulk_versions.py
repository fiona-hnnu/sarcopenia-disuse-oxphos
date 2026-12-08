#!/usr/bin/env python3
"""版本类产物（bulk 接口 0.2.19 第 6 节；口径-版本类产物端口-v001）：各进程运行时自报软件版本，VERSIONS 进程汇总成
versions/software_versions.yml。格式沿用 nf-core 的 versions.yml：`"<进程名>":` 下每行 `"<软件>": "<版本>"`。

  bulk_versions.py report --process <进程名> --out versions.yml [--tools-dir out/logs]
      Python：运行本脚本的解释器（与主脚本同一任务环境里 python3 解析到的同一个，不是主脚本进程本身）报 platform.python_version()；
      外部程序：读本任务自己写的 <tools-dir>/*.tools.json，取主脚本当时实际执行的程序 --version 第一行，抽出版本号
      （第一个以数字开头的记号，去掉前导 v；抽不出就写原文）。原文与路径仍在工具日志里。
  bulk_versions.py collate --out <文件> --nextflow <版本> [--resolver-python <版本>] <各进程的 versions.yml>...
      相同的块只留一份，同一进程两份内容不同即报错；加 "Workflow"（Nextflow）与 "INPUT_RESOLVER"（输入解析程序自报的 Python），
      按进程键排序写出。不写路径、时间、主机名，同一安装上重跑逐字节相同。

只用标准库。
"""
import argparse
import json
import os
import platform
import re
import sys
from pathlib import Path

KEY = re.compile(r"[A-Za-z_][A-Za-z0-9_:.-]*")
VERSION_TOKEN = re.compile(r"(?<![\w.])[vV]?(\d[0-9A-Za-z.+_-]*)")
BLOCK_HEAD = re.compile(r'("(?:[^"\\]|\\.)*"):')
BLOCK_ITEM = re.compile(r'    ("(?:[^"\\]|\\.)*"): ("(?:[^"\\]|\\.)*")')


class VersionsError(Exception):
    pass


def q(s):
    return json.dumps(s, ensure_ascii=True)


def render_block(process, items):
    if not KEY.fullmatch(process):
        raise VersionsError(f"进程名不合规：{process!r}")
    if not items:
        raise VersionsError(f"{process} 没有任何软件版本")
    lines = [f"{q(process)}:"]
    for name in sorted(items, key=str.casefold):
        v = items[name]
        if not isinstance(name, str) or not name.strip() or not isinstance(v, str) or not v.strip() or "\n" in v:
            raise VersionsError(f"{process} 的 {name!r} 版本不合规：{v!r}")
        lines.append(f"    {q(name)}: {q(v)}")
    return "\n".join(lines) + "\n"


def parse_blocks(text, label):
    """只认本程序写出的形式：块头 `"<进程>":`，其下每行四个空格缩进的 `"<软件>": "<版本>"`。返回 {进程: {软件: 版本}}。"""
    out, cur = {}, None
    for n, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        h = BLOCK_HEAD.fullmatch(line)
        if h:
            cur = json.loads(h.group(1))
            if cur in out:
                raise VersionsError(f"{label} 第 {n} 行：进程 {cur} 重复")
            out[cur] = {}
            continue
        i = BLOCK_ITEM.fullmatch(line)
        if not i or cur is None:
            raise VersionsError(f"{label} 第 {n} 行不是版本文件的写法：{line[:120]!r}")
        name, version = json.loads(i.group(1)), json.loads(i.group(2))
        if name in out[cur]:
            raise VersionsError(f"{label} 第 {n} 行：{cur} 的 {name} 重复")
        out[cur][name] = version
    if not out or any(not v for v in out.values()):
        raise VersionsError(f"{label} 是空的或有空块")
    return out


def extract_version(line):
    m = VERSION_TOKEN.search(line or "")
    return m.group(1) if m else (line or "").strip() or "unknown"


def report(process, tools_dir=None, python_version=None):
    items = {"Python": python_version or platform.python_version()}
    if tools_dir and Path(tools_dir).is_dir():
        for log in sorted(Path(tools_dir).glob("*.tools.json")):
            try:
                body = json.loads(log.read_text(encoding="utf-8"))
            except (OSError, ValueError) as exc:
                raise VersionsError(f"工具日志读不了：{log.name}（{exc}）")
            for entry in (body.get("versions") or {}).values():
                name, version = entry.get("program"), extract_version(entry.get("version_output"))
                if not isinstance(name, str) or not name:
                    raise VersionsError(f"{log.name} 的 versions 条目没有程序名")
                if items.get(name, version) != version:
                    raise VersionsError(f"{process} 里 {name} 报出两个版本：{items[name]}、{version}")
                items[name] = version
    return render_block(process, items)


def collate(paths, nextflow, resolver_python=None):
    blocks = {}
    for path in paths:
        text = Path(path).read_text(encoding="utf-8")
        for process, items in parse_blocks(text, str(path)).items():
            if process in ("Workflow", "INPUT_RESOLVER"):
                raise VersionsError(f"{path}：进程报告不能用保留键 {process}")
            # CrossMap、不可检验的检验不调 plink），软件集合取并集；同名软件报出不同版本才非零退出
            merged = blocks.setdefault(process, {})
            for name, version in items.items():
                if name in merged and merged[name] != version:
                    raise VersionsError(f"进程 {process} 的两个任务报出 {name} 的不同版本：{merged[name]} 与 {version}")
                merged[name] = version
    if not blocks:
        raise VersionsError("没有任何进程的版本报告")
    blocks["Workflow"] = {"Nextflow": nextflow}
    if resolver_python:
        blocks["INPUT_RESOLVER"] = {"Python": resolver_python}
    return "".join(render_block(k, blocks[k]) for k in sorted(blocks))


def write(path, text):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name("." + p.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, p)


def main(argv=None):
    ap = argparse.ArgumentParser(description="版本类产物：自报与汇总")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("report")
    r.add_argument("--process", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--tools-dir")
    k = sub.add_parser("collate")
    k.add_argument("--out", required=True)
    k.add_argument("--nextflow", required=True)
    k.add_argument("--resolver-python")
    k.add_argument("reports", nargs="+")
    a = ap.parse_args(argv)
    try:
        text = report(a.process, a.tools_dir) if a.cmd == "report" else collate(a.reports, a.nextflow, a.resolver_python)
        write(a.out, text)
    except (VersionsError, OSError) as exc:
        sys.stderr.write(f"错误：{exc}\n")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
