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
    if (!(params.export_crate in [true, false, 'true', 'false'])) error 'export_crate must be true or false'
    UTILS_BIOMOUNT(evidence, params.export_crate.toString() == 'true')
    UTILS_BIOMOUNT.out.summary.view { it.text }
}
