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
    void onFlowCreate(Session session) {
        try {
            lockReferences(session)
        } catch (Exception failure) {
            // Nextflow logs a thrown observer exception at debug level and continues.
            session.abort(failure)
        }
    }

    private static void lockReferences(Session session) {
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
        def cmd = ['bm', 'lock', '--workflow', name, '--revision', revision, '--root', root,
                   '--params', '-', '--out', dest]
        def pin = System.getenv('BM_LOCK_EXPECT')
        if (pin != null) cmd.addAll(['--check', '--expect', pin])
        def proc = new ProcessBuilder(cmd).redirectError(ProcessBuilder.Redirect.INHERIT)
                                          .redirectOutput(ProcessBuilder.Redirect.INHERIT).start()
        proc.outputStream.withCloseable { it.write(JsonOutput.toJson(new TreeMap(refs)).getBytes('UTF-8')) }
        if (proc.waitFor() != 0) throw new IllegalStateException('Workflow lock failed')
    }
}
