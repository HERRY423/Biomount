nextflow.enable.dsl=2

params.workspace = null
params.dependencies = null
params.reads = null
params.outdir = 'biomount-results'

process PLAN {
    cache false
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path workspace, stageAs: 'evidence'
    path dependencies, stageAs: 'dependencies.json'
    path reads, stageAs: 'reads.json'

    output:
    path '*/plan.json'

    script:
    def citation = reads ? '--read-set reads.json' : ''
    """
    umask 077
    biomount workflow plan --workspace evidence --dependencies dependencies.json \
        ${citation} --outdir .
    """
}

process EXTRACT {
    tag { steps.join(",") }
    cache 'deep'
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    tuple val(generation), val(steps), path(plan, stageAs: 'plan.json')
    path workspace, stageAs: 'evidence'

    output:
    path "${generation}/steps/*.json"

    script:
    def commands = steps.collect { step ->
        "biomount workflow extract --workspace evidence --plan plan.json --step '${step}' --parents-dir '${generation}/steps' --out '${generation}/steps/${step}.json'"
    }.join('\n')
    """
    umask 077
    ${commands}
    """
}

workflow {
    if (!params.workspace || !params.dependencies) error 'Supply --workspace and --dependencies'
    def workspace = file(params.workspace, checkIfExists: true)
    def dependencies = file(params.dependencies, checkIfExists: true)
    def reads = params.reads ? file(params.reads, checkIfExists: true) : []
    PLAN(workspace, dependencies, reads)
    selected = PLAN.out.flatMap { path ->
        def plan = new groovy.json.JsonSlurper().parseText(path.text)
        plan.execution_groups.collect { steps ->
            tuple(plan.plan_id, steps, path)
        }
    }
    EXTRACT(selected, workspace)
}
