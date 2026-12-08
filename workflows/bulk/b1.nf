// B1 读入与统一（能力 bulk-rnaseq，方法验证范围见稿件：结果一律暂定）。接口 workflows/bulk/INTERFACE.md 第 1 节。
// 每个数据集一个任务（b1_read.R），全部完成后 B1_STATUS 汇总；状态文件按 common.nf 的做法在 onComplete 里最后写。
include { validateParameters } from 'plugin/nf-schema'
include { shellQuote; claimOutputDir; finalizeStatus; VERSIONS } from './common.nf'

process B1_READ {
    tag "${dataset_id}"

    input:
    val dataset_id
    path table_dir, stageAs: 'tabdir'     // expr_datasets 表所在目录：表与 expr_path 所指的文件都在其下（接口 1.1）
    val table_name
    path samples, stageAs: 'in/samples.tsv'

    output:
    path "out/b1/${dataset_id}", emit: dir
    path 'versions.yml', emit: versions

    script:
    """
    # runtime ${task.ext.runtime_fingerprint ?: 'unbound'}
    b1_read.R --expr-datasets tabdir/${shellQuote(table_name)} --samples in/samples.tsv --dataset-id ${shellQuote(dataset_id)} --versions versions.yml --outdir out
    """
}

process B1_STATUS {
    input:
    path datasets, stageAs: 'in/datasets.tsv'
    path dirs, stageAs: 'b1/*'

    output:
    path 'b1_status.json', emit: status
    path 'versions.yml', emit: versions

    script:
    """
    # runtime ${task.ext.runtime_fingerprint ?: 'unbound'}
    b1_status.R --expr-datasets in/datasets.tsv --b1-dir b1 --versions versions.yml --out b1_status.json
    """
}

process LICENSE_FILE {
    input:
    path license, stageAs: 'source/LICENSE'

    output:
    path 'LICENSE', emit: file

    script:
    """
    cp source/LICENSE LICENSE
    """
}

workflow {
    main:
    validateParameters(parameters_schema: "${projectDir}/b1_schema.json")
    claimOutputDir(workflow.outputDir)
    datasets = file(params.expr_datasets, checkIfExists: true)  // 端口名 expr_datasets（G6 补记），脚本参数同名 --expr-datasets
    ids = Channel.fromPath(datasets).splitCsv(sep: '\t', header: true, quote: '\u0000').map { r -> r.dataset_id }
    B1_READ(ids, datasets.parent, datasets.name, file(params.samples, checkIfExists: true))
    B1_STATUS(datasets, B1_READ.out.dir.collect())
    VERSIONS(B1_READ.out.versions.mix(B1_STATUS.out.versions).collect(), workflow.nextflow.version.toString())
    LICENSE_FILE(file("${projectDir}/../../LICENSE", checkIfExists: true))
    statusProduced = []
    B1_STATUS.out.status.subscribe { f -> statusProduced.add(f) }
    required = datasets.readLines().drop(1).findAll { it }.collect { l -> "b1/${l.split('\t')[0]}/counts.json".toString() }

    publish:
    b1 = B1_READ.out.dir
    versions = VERSIONS.out.file
    license = LICENSE_FILE.out.file

    onComplete:
    finalizeStatus(workflow.outputDir, workflow.success, statusProduced, 'b1', required + ['versions/software_versions.yml'])
}

output {
    b1 {
        path { d -> d >> "b1/${d.name}" }
    }
    versions {
        path { f -> f >> "versions/${f.name}" }
    }
    license {
        path { f -> f >> "${f.name}" }
    }
}
