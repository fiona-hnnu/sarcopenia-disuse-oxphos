// B4 标定（能力 bulk-rnaseq，方法验证范围见稿件：结果一律暂定）。接口 workflows/bulk/INTERFACE.md 第 4 节。
include { validateParameters } from 'plugin/nf-schema'
include { shellQuote; claimOutputDir; finalizeStatus; VERSIONS } from './common.nf'

process B4_CALIBRATE {
    input:
    path b1_root, stageAs: 'b1root/b1'  // b1_root 是 B1 的 b1 目录（b1_bundle 产物的目录根）；R 脚本按 b1root/b1/<id>/ 读
    path signature, stageAs: 'in/signature.tsv'
    path exclusion, stageAs: 'in/exclusion.tsv'
    path measures, stageAs: 'in/measures.tsv'
    path calib_groups, stageAs: 'in/calib_groups.tsv'

    output:
    path 'out/b4', emit: dir
    path 'out/status/b4_status.json', emit: status
    path 'versions.yml', emit: versions

    script:
    """
    # runtime ${task.ext.runtime_fingerprint ?: 'unbound'}
    b4_calibrate.R --b1-root b1root --signature in/signature.tsv --exclusion in/exclusion.tsv --measures in/measures.tsv \\
      --calib-groups in/calib_groups.tsv --signature-version ${params.signature_version} --coverage-min ${params.coverage_min} \\
      --n-boot ${params.n_boot} --seed-boot ${params.seed_boot} --versions versions.yml --outdir out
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
    validateParameters(parameters_schema: "${projectDir}/b4_schema.json")
    claimOutputDir(workflow.outputDir)
    B4_CALIBRATE(file(params.b1_root, checkIfExists: true, type: 'dir'), file(params.signature, checkIfExists: true),
                 file(params.exclusion, checkIfExists: true), file(params.measures, checkIfExists: true),
                 file(params.calib_groups, checkIfExists: true))
    VERSIONS(B4_CALIBRATE.out.versions.collect(), workflow.nextflow.version.toString())
    LICENSE_FILE(file("${projectDir}/../../LICENSE", checkIfExists: true))
    statusProduced = []
    B4_CALIBRATE.out.status.subscribe { f -> statusProduced.add(f) }

    publish:
    b4 = B4_CALIBRATE.out.dir
    versions = VERSIONS.out.file
    license = LICENSE_FILE.out.file

    onComplete:
    finalizeStatus(workflow.outputDir, workflow.success, statusProduced, 'b4', ['b4/calibration.tsv', 'versions/software_versions.yml'])
}

output {
    b4 {
        path { d -> d >> "b4" }
    }
    versions {
        path { f -> f >> "versions/${f.name}" }
    }
    license {
        path { f -> f >> "${f.name}" }
    }
}
