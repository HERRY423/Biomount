package biomount

import groovy.json.JsonOutput
import nextflow.Session
import nextflow.plugin.BasePlugin
import nextflow.trace.TraceObserver
import nextflow.trace.TraceObserverFactory
import org.pf4j.PluginWrapper

class BiomountPlugin extends BasePlugin {
    BiomountPlugin(PluginWrapper wrapper) { super(wrapper) }
}

class BiomountFactory implements TraceObserverFactory {
    Collection<TraceObserver> create(Session session) { [new BiomountObserver()] }
}

class BiomountObserver implements TraceObserver {
    private Session workflowSession
    private String sourcePin
    private String recipe = System.getenv('BM_LOCK_PLAN')

    void onFlowCreate(Session session) {
        try {
            if (recipe) {
                workflowSession = session
                sourcePin = lockReferences(session, true)
            } else {
                lockReferences(session, false)
            }
        } catch (Exception failure) {
            // Nextflow logs a thrown observer exception at debug level and continues.
            session.abort(failure)
        }
    }

    void onFlowComplete() {
        if (!recipe || !sourcePin || !workflowSession.isSuccess()) return
        try {
            lockReferences(workflowSession, false)
        } catch (Exception failure) {
            workflowSession.abort(failure)
        }
    }

    private String lockReferences(Session session, boolean preflight) {
        // Forward explicitly supported local reference parameters only.
        def fields = ['fasta', 'gtf', 'gencode_gtf', 'vep_cache', 'vep_cache_path', 'clinvar',
                      'clinvar_vcf', 'gnomad', 'gnomad_vcf', 'gnomad_genomes', 'gnomad_exomes',
                      'transcript_fasta', 'genome', 'vep_genome', 'vep_species', 'vep_cache_version',
                      'vep_version', 'clinvar_version', 'gnomad_version', 'gencode_version']
        def refs = session.params.findAll { key, value -> fields.contains(key) && value != null }
        def name = session.manifest.name
        def revision = session.manifest.version
        if (!name || !revision) throw new IllegalArgumentException('Missing workflow manifest name or version')
        def dest = System.getenv('BM_LOCK_OUT') ?: 'biomount.lock'
        def root = System.getenv('BM_LOCK_ROOT') ?: '.'
        def cmd = ['bm', 'lock', '--workflow', name, '--revision', revision, '--root', root, '--params', '-']
        def pin = System.getenv('BM_LOCK_EXPECT')
        if (recipe) {
            if (pin || System.getenv('BM_LOCK_OUT'))
                throw new IllegalArgumentException('Plan mode seals BM_LOCK_ROOT/biomount.lock. Check the pin separately.')
            cmd.addAll(['--plan', recipe])
            if (preflight) cmd.add('--preflight')
            else cmd.addAll(['--expect-sources', sourcePin])
        } else {
            cmd.addAll(['--out', dest])
            if (pin != null) cmd.addAll(['--check', '--expect', pin])
        }
        def builder = new ProcessBuilder(cmd).redirectError(ProcessBuilder.Redirect.INHERIT)
        if (!preflight) builder.redirectOutput(ProcessBuilder.Redirect.INHERIT)
        def proc = builder.start()
        proc.outputStream.withCloseable { it.write(JsonOutput.toJson(new TreeMap(refs)).getBytes('UTF-8')) }
        def checksum = preflight ? proc.inputStream.getText('UTF-8').trim() : null
        if (proc.waitFor() != 0 || (preflight && !(checksum ==~ /[a-f0-9]{64}/)))
            throw new IllegalStateException('Workflow lock failed')
        return checksum
    }
}
