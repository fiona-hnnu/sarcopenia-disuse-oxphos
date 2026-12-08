// B3 解释比例（能力 bulk-rnaseq，方法验证范围见稿件：结果一律暂定）。接口 workflows/bulk/INTERFACE.md 第 3 节。
// resample_index、random_sets 为可选外部输入（对数用）；不给时参数写 NA。
include { validateParameters } from 'plugin/nf-schema'
include { shellQuote; claimOutputDir; finalizeStatus; VERSIONS } from './common.nf'

process B3_EXPLAIN {
    input:
    path b1_root, stageAs: 'b1root/b1'  // b1_root 是 B1 的 b1 目录（b1_bundle 产物的目录根）；R 脚本按 b1root/b1/<id>/ 读
    path signature, stageAs: 'in/signature.tsv'
    path gene_sets, stageAs: 'in/gene_sets.tsv'
    path cohorts, stageAs: 'in/cohorts.tsv'
    path exclusion, stageAs: 'in/exclusion.tsv'
    path extra, stageAs: 'ext/*'

    output:
    path 'out/b3', emit: dir
    path 'out/status/b3_status.json', emit: status
    path 'versions.yml', emit: versions

    script:
    def ri = params.resample_index ? "--resample-index ext/${file(params.resample_index).name}" : ''
    def rs = params.random_sets ? "--random-sets ext/${file(params.random_sets).name}" : ''
    def sn = params.seed_null != null ? "--seed-null ${params.seed_null}" : ''
    """
    # runtime ${task.ext.runtime_fingerprint ?: 'unbound'}
    b3_explain.R --b1-root b1root --signature in/signature.tsv --gene-sets in/gene_sets.tsv --cohorts in/cohorts.tsv \\
      --exclusion in/exclusion.tsv --signature-version ${params.signature_version} --signature-main ${params.signature_main} --outcome-set ${shellQuote(params.outcome_set)} \\
      --fiber-covariate ${params.fiber_covariate} --coverage-min ${params.coverage_min} --min-group-n ${params.min_group_n} \\
      --n-boot ${params.n_boot} --seed-boot ${params.seed_boot} --max-void-frac ${params.max_void_frac} --n-null ${params.n_null} \\
      ${sn} ${ri} ${rs} --versions versions.yml --outdir out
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
    validateParameters(parameters_schema: "${projectDir}/b3_schema.json")
    claimOutputDir(workflow.outputDir)
    if (params.resample_index && params.random_sets && file(params.resample_index).name == file(params.random_sets).name) {
        error "resample_index 与 random_sets 的文件名不能相同"
    }
    extra = [params.resample_index, params.random_sets].findAll { it }.collect { p -> file(p, checkIfExists: true) }
    B3_EXPLAIN(file(params.b1_root, checkIfExists: true, type: 'dir'), file(params.signature, checkIfExists: true),
               file(params.gene_sets, checkIfExists: true), file(params.cohorts, checkIfExists: true),
               file(params.exclusion, checkIfExists: true), extra)
    VERSIONS(B3_EXPLAIN.out.versions.collect(), workflow.nextflow.version.toString())
    LICENSE_FILE(file("${projectDir}/../../LICENSE", checkIfExists: true))
    statusProduced = []
    B3_EXPLAIN.out.status.subscribe { f -> statusProduced.add(f) }

    publish:
    b3 = B3_EXPLAIN.out.dir
    versions = VERSIONS.out.file
    license = LICENSE_FILE.out.file

    onComplete:
    finalizeStatus(workflow.outputDir, workflow.success, statusProduced, 'b3', ['b3/cohorts.tsv', 'b3/pooled.tsv', 'b3/null.tsv', 'versions/software_versions.yml'])
}

output {
    b3 {
        path { d -> d >> "b3" }
    }
    versions {
        path { f -> f >> "versions/${f.name}" }
    }
    license {
        path { f -> f >> "${f.name}" }
    }
}
