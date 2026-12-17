process BIOMOUNT_VERIFY {
    label 'process_single'
    cache false
    stageInMode 'copy'

    input:
    tuple path(baseline, stageAs: 'before'), path(current, stageAs: 'after'), path(rules, stageAs: 'graph.json')
    val export_crate

    output:
    path 'proof', emit: proof
    path 'summary.json', emit: summary
    path 'receipt', optional: true, emit: receipt
    path 'versions.yml', emit: versions

    script:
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
