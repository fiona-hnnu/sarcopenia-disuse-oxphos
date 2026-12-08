#!/usr/bin/env python3
"""只读核对本项目锁文件、explicit 清单及可选 conda-meta；不求解、安装或下载。

依赖 PyYAML（已有基线依赖）和 Python >=3.11。仅支持本清单现有的通配符版本约束，
不是 conda 求解器，也不证明包可导入、post-link 数据完整或运行版本已经实测。
"""
import argparse
import fnmatch
import hashlib
import json
from pathlib import Path
import re
import sys
import tomllib
from urllib.parse import urlsplit

import yaml


def require(condition, message):
    if not condition:
        raise ValueError(message)


def explicit_name(directory, explicit=None):
    """explicit 清单文件名：显式给出 > <环境目录名>.linux-64.explicit.txt > 目录内唯一的 *.explicit.txt。"""
    if explicit:
        return explicit
    default = f'{directory.name}.linux-64.explicit.txt'
    if (directory / default).is_file():
        return default
    found = sorted(p.name for p in directory.glob('*.explicit.txt'))
    require(len(found) == 1, '找不到唯一的 explicit 清单，请用 --explicit 指定: ' + ', '.join(found))
    return found[0]


def check(directory, conda_meta=None, explicit=None):
    paths = {name: directory / name for name in ('pixi.toml', 'pixi.lock', explicit_name(directory, explicit))}
    manifest = tomllib.loads(paths['pixi.toml'].read_text())
    lock = yaml.safe_load(paths['pixi.lock'].read_text())
    require(lock['version'] == 7, '不支持的锁格式版本')
    require(manifest['workspace']['platforms'] == ['linux-64'], '平台必须为 linux-64')
    env = lock['environments']['default']
    channels = [f'https://conda.anaconda.org/{c}/' for c in manifest['workspace']['channels']]
    require([c['url'] for c in env['channels']] == channels, '渠道与 manifest 不对应')
    refs = [p['conda'] for p in env['packages']['linux-64']]
    require(len(refs) == len(set(refs)) and refs, '锁引用重复或为空')
    packages = {p['conda']: p for p in lock['packages']}
    require(len(packages) == len(lock['packages']), '锁包 URL 重复')
    require(set(refs) == set(packages), '锁引用与包记录不一致')
    locked = {}
    names = {}
    for url in refs:
        record = packages[url]
        require(any(url.startswith(c) for c in channels), '锁包不在声明渠道中')
        subdir, filename = urlsplit(url).path.rsplit('/', 2)[-2:]
        require(subdir in ('linux-64', 'noarch'), '包平台不匹配')
        require(filename.endswith(('.conda', '.tar.bz2')), '未知包格式')
        stem = filename.removesuffix('.conda').removesuffix('.tar.bz2')
        name, version, build = stem.rsplit('-', 2)
        require(name not in names, '包名重复: ' + name)
        require(re.fullmatch('[0-9a-f]{32}', record['md5']), '缺少有效 MD5')
        require(re.fullmatch('[0-9a-f]{64}', record['sha256']), '缺少有效 SHA256')
        locked[url] = record['md5']
        names[name] = {'version': version, 'build': build}
    lines = [s.strip() for s in paths[explicit_name(directory, explicit)].read_text().splitlines()
             if s.strip() and not s.startswith('#')]
    require(lines and lines[0] == '@EXPLICIT', '清单缺少 @EXPLICIT')
    explicit = {}
    for line in lines[1:]:
        url, md5 = line.rsplit('#', 1)
        require(url not in explicit, 'explicit URL 重复')
        explicit[url] = md5
    require(locked == explicit, 'explicit 与 lock 的 URL/MD5 不一致')
    for name, spec in manifest['dependencies'].items():
        require(name in names, 'manifest 依赖缺失: ' + name)
        version = names[name]['version']
        if isinstance(spec, str) and re.fullmatch(r'>=[0-9.]+,<[0-9.]+', spec):
            lower, upper = spec[2:].split(',<')
            def numeric(value):
                parts = [int(field) for field in value.split('.')]
                while parts and parts[-1] == 0:
                    parts.pop()
                return tuple(parts)
            valid = numeric(lower) <= numeric(version) < numeric(upper)
        else:
            require(isinstance(spec, str) and re.fullmatch(r'[a-zA-Z0-9.*]+', spec), 'Unsupported manifest constraint: ' + name)
            valid = fnmatch.fnmatchcase(version, spec) or (spec.endswith('.*') and version == spec[:-2])
        require(valid, 'Locked version violates manifest constraint: ' + name)
    if conda_meta is not None:
        installed = {}
        for path in conda_meta.glob('*.json'):
            record = json.loads(path.read_text())
            url = record['url']
            require(url not in installed, '安装记录 URL 重复')
            name = record['name']
            require(name in names and record['version'] == names[name]['version']
                    and record['build'] == names[name]['build'], '安装版本/构建不匹配: ' + name)
            installed[url] = record['md5']
        require(installed == locked, 'conda-meta 与 lock 的 URL/MD5 不一致')
    return {'packages': len(locked), 'platform': 'linux-64',
            'manifest_dependencies': len(manifest['dependencies']),
            'versions': {name: names[name]['version'] for name in manifest['dependencies']},
            'sha256': {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in paths.items()},
            'conda_meta_checked': conda_meta is not None,
            'runtime_imports_checked': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', nargs='?', type=Path,
                        default=Path(__file__).resolve().parents[1] / 'workflows/envs/bulk')
    parser.add_argument('--conda-meta', type=Path)
    parser.add_argument('--explicit', help='explicit 清单文件名（默认 <环境目录名>.linux-64.explicit.txt，或目录内唯一的 *.explicit.txt）')
    args = parser.parse_args()
    try:
        result = check(args.directory, args.conda_meta, args.explicit)
    except (OSError, ValueError, KeyError, TypeError, yaml.YAMLError) as exc:
        print('环境清单核对失败: ' + str(exc), file=sys.stderr)
        return 1
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == '__main__':
    sys.exit(main())
