process BIOMOUNT_VERIFY {
    tag "${meta.id}"
    label 'process_single'
    cache false
    stageInMode 'copy'

    input:
    tuple val(meta), path(baseline, stageAs: 'before'), path(current, stageAs: 'after'), path(rules, stageAs: 'graph.json')
    val export_crate

    output:
    tuple val(meta), path('proof'), emit: proof
    tuple val(meta), path('summary.json'), emit: summary
    tuple val(meta), path('receipt'), optional: true, emit: receipt
    path 'versions.yml', emit: versions
    tuple val("${task.process}"), val('biomount'), eval('python -c "import biomount; print(biomount.__version__)"'), emit: versions_biomount, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (!(export_crate instanceof Boolean)) error 'export_crate must be a Boolean'
    def publish = export_crate ? '''
        bm publish --baseline before --current after --rules graph.json --out receipt
        bm publish --baseline before --current after --rules graph.json --verify receipt
    ''' : ''
    """
    umask 077
    bm claim --baseline before --current after --rules graph.json --out proof
    bm claim --baseline before --current after --rules graph.json --verify proof > summary.json
    ${publish}
    python -c "import biomount; print('BIOMOUNT_VERIFY:'); print('  biomount:', biomount.__version__)" > versions.yml
    """
}
