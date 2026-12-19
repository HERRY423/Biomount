# nf-biomount

## Summary

Keep local reference inputs and a completed workflow result linked to a replayable Biomount lock. The observer reads selected reference parameters, a workflow name and a version. A study plan can bind completed output files to the claims in a paper.

## Get Started

Use a local Nextflow 25.10.4 installation, Java 21 and a working `bm` executable. Build an archive with Gradle 8.14 and `gradle assemble`. For a local development installation, point `NXF_HOME` at a new directory, then run `sh install.sh "$(command -v nextflow)"` with the full Nextflow distribution. The plugin has no published registry dependency for this local installation.

## Examples

Load the installed plugin in `nextflow.config`. Supply the actual manifest identity and a relative reference path under `BM_LOCK_ROOT`.

```groovy
plugins { id 'nf-biomount@0.1.0' }
manifest {
    name = 'example-lab/study.v2'
    version = '1.2.0'
}
params.genome = 'GRCh38'
params.clinvar_vcf = 'sites.vcf.gz'
```

Set `BM_LOCK_PLAN=plan.json` to pin references on entry and seal the specified outputs only after a successful workflow. Use `BM_LOCK_OUT` for a new lock or `BM_LOCK_EXPECT` for a pinned replay. Check the Nextflow exit status. Use the [workflow guide](https://github.com/HERRY423/Biomount/blob/main/docs/workflows.md) for the input contract.

## License

Apache License 2.0. See the [Biomount license](https://github.com/HERRY423/Biomount/blob/main/LICENSE).
