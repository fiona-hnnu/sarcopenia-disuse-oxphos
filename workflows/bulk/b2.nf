// B2 签名（能力 bulk-rnaseq，方法验证范围见稿件：结果一律暂定）。接口 workflows/bulk/INTERFACE.md 第 2 节。输入 b1_root 为 B1 的 b1 目录（b1_bundle 产物的目录根，内含 <dataset_id>/）。
include { validateParameters } from 'plugin/nf-schema'
include { shellQuote; claimOutputDir; finalizeStatus; VERSIONS } from './common.nf'

process B2_SIGNATURE {
    input:
    path b1_root, stageAs: 'b1root/b1'  // b1_root 是 B1 的 b1 目录（b1_bundle 产物的目录根）；R 脚本按 b1root/b1/<id>/ 读
    path contrasts, stageAs: 'in/contrasts.tsv'
    path exclusion, stageAs: 'in/exclusion.tsv'

    output:
    path 'out/b2', emit: dir
    path 'out/status/b2_status.json', emit: status
    path 'versions.yml', emit: versions

    script:
    """
    # runtime ${task.ext.runtime_fingerprint ?: 'unbound'}
    b2_signature.R --b1-root b1root --contrasts in/contrasts.tsv --exclusion in/exclusion.tsv \\
      --signature-id ${shellQuote(params.signature_id)} --design ${params.design} --n-genes ${params.n_genes} \\
      --present-num ${params.present_num} --present-den ${params.present_den} --agree-num ${params.agree_num} \\
      --agree-den ${params.agree_den} --single-q ${params.single_q} --main-signature ${params.main_signature} --versions versions.yml --outdir out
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
    validateParameters(parameters_schema: "${projectDir}/b2_schema.json")
    claimOutputDir(workflow.outputDir)
    B2_SIGNATURE(file(params.b1_root, checkIfExists: true, type: 'dir'), file(params.contrasts, checkIfExists: true),
                 file(params.exclusion, checkIfExists: true))
    VERSIONS(B2_SIGNATURE.out.versions.collect(), workflow.nextflow.version.toString())
    LICENSE_FILE(file("${projectDir}/../../LICENSE", checkIfExists: true))
    statusProduced = []
    B2_SIGNATURE.out.status.subscribe { f -> statusProduced.add(f) }

    publish:
    b2 = B2_SIGNATURE.out.dir
    versions = VERSIONS.out.file
    license = LICENSE_FILE.out.file

    onComplete:
    finalizeStatus(workflow.outputDir, workflow.success, statusProduced, 'b2', ['b2/signature.tsv', 'b2/meta.tsv', 'b2/summary.json', 'versions/software_versions.yml'])
}

output {
    b2 {
        path { d -> d >> "b2" }
    }
    versions {
        path { f -> f >> "versions/${f.name}" }
    }
    license {
        path { f -> f >> "${f.name}" }
    }
}
