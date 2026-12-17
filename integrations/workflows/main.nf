nextflow.enable.dsl=2
include { UTILS_BIOMOUNT } from './subworkflows/utils_biomount/main'

params.baseline = null
params.current = null
params.rules = null
params.export_crate = false

workflow {
    evidence = Channel.value(tuple(file(params.baseline, checkIfExists: true),
                                   file(params.current, checkIfExists: true),
                                   file(params.rules, checkIfExists: true)))
    UTILS_BIOMOUNT(evidence, params.export_crate)
    UTILS_BIOMOUNT.out.summary.view { it.text }
}
