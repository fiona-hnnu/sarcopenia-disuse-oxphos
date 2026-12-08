// bulk 各入口共用的 Groovy 辅助（被 b1.nf … b4.nf 以 include 引入）。
// 成功条件：Nextflow 退出码为 0，且 status/<节点>_status.json 存在。状态文件不经 output 块发布，
// 由入口在 onComplete 里、Nextflow 结束全部发布之后，从任务目录复制进输出目录（先写临时名，再原子改名）；运行失败不写。

def shellQuote(value) {
    return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

// 输出目录在启动时就建好；已存在即拒绝，保护旧结果
def claimOutputDir(outputPath) {
    java.nio.file.Files.createDirectories(outputPath.parent)
    try {
        java.nio.file.Files.createDirectory(outputPath)
    }
    catch (java.nio.file.FileAlreadyExistsException ignored) {
        error "输出目录 ${outputPath} 已存在；须使用新的 run_id 或新的 -output-dir，旧结果保留"
    }
}

def finalizeStatus(outDir, success, produced, node, requiredOutputs) {
    def name = "${node}_status.json"
    if (!success) {
        log.warn "运行未成功，不写 status/${name}"
        return false
    }
    if (produced.size() != 1) {
        log.error "状态产物应恰有一份，实际 ${produced.size()} 份；不写 status/${name}（这次运行按失败处理）"
        return false
    }
    def missing = requiredOutputs.findAll { rel -> !java.nio.file.Files.exists(outDir.resolve(rel)) }
    if (missing) {
        log.error "输出目录缺 ${missing}，不写 status/${name}（这次运行按失败处理）"
        return false
    }
    def statusDir = outDir.resolve('status')
    java.nio.file.Files.createDirectories(statusDir)
    def tmp = statusDir.resolve(".${name}.tmp")
    try {
        java.nio.file.Files.copy(produced[0], tmp, java.nio.file.StandardCopyOption.REPLACE_EXISTING)
        java.nio.file.Files.move(tmp, statusDir.resolve(name), java.nio.file.StandardCopyOption.ATOMIC_MOVE)
    }
    catch (java.io.IOException e) {
        java.nio.file.Files.deleteIfExists(tmp)
        log.error "写 status/${name} 失败：${e.message}（这次运行按失败处理）"
        return false
    }
    return true
}

// 版本类产物（接口 0.2.19 第 6 节；口径-版本类产物端口-v001）：各分析进程写自己的 versions.yml（R 脚本的 --versions），
// 这里收齐后由 bulk_versions.py 去重、按进程键排序，加 "Workflow"（Nextflow 版本），写 versions/software_versions.yml。
// 暂存名用 find 收（单份与多份时暂存目录的写法不同，不依赖其中一种）；汇总不写路径与时间，同一安装上重跑逐字节相同。
process VERSIONS {
    input:
    path reports, stageAs: 'in/?/*'
    val nextflow_version

    output:
    path 'out/versions/software_versions.yml', emit: file

    script:
    """
    # runtime ${task.ext.runtime_fingerprint ?: 'unbound'}
    bulk_versions.py collate --out out/versions/software_versions.yml --nextflow ${shellQuote(nextflow_version)} \$(find -L in -name versions.yml | LC_ALL=C sort)
    """
}
