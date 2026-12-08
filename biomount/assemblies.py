"""Reference assembly selection for Ensembl and gnomAD small-variant queries."""

from .config import CONFIG


class ToolInputError(ValueError):
    """Invalid arguments supplied by the caller."""


DEFAULT_DATASETS = {"GRCh37": "gnomad_r2_1", "GRCh38": "gnomad_r4"}
# Small-variant enum and reference genomes: broadinstitute/gnomad-browser, graphql-api/src/datasets.ts.
DATASET_BUILDS = {
    **dict.fromkeys(("exac", "gnomad_r2_1", "gnomad_r2_1_controls", "gnomad_r2_1_non_neuro",
                     "gnomad_r2_1_non_cancer", "gnomad_r2_1_non_topmed"), "GRCh37"),
    **dict.fromkeys(("gnomad_r4", "gnomad_r4_non_ukb", "gnomad_r3", "gnomad_r3_controls_and_biobanks",
                     "gnomad_r3_non_cancer", "gnomad_r3_non_neuro", "gnomad_r3_non_topmed",
                     "gnomad_r3_non_v2"), "GRCh38"),
}


def assembly_name(build=None):
    if build is None:
        return "GRCh38"
    for assembly in DEFAULT_DATASETS:
        if isinstance(build, str) and build.upper() == assembly.upper():
            return assembly
    raise ToolInputError("--build must be GRCh38 or GRCh37")


def gnomad_selection(build=None, dataset=None):
    """An explicit assembly takes precedence over an incompatible environment default."""
    selected = CONFIG.gnomad_dataset if dataset is None else dataset
    if not isinstance(selected, str) or selected not in DATASET_BUILDS:
        raise ToolInputError("unknown gnomAD small-variant dataset")
    assembly = DATASET_BUILDS[selected] if build is None else assembly_name(build)
    if DATASET_BUILDS[selected] != assembly:
        if dataset is not None:
            raise ToolInputError(f"--dataset {selected} uses {DATASET_BUILDS[selected]}, incompatible with --build {assembly}")
        selected = DEFAULT_DATASETS[assembly]
    return assembly, selected
