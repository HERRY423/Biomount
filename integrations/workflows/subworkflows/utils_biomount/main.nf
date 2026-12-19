include { BIOMOUNT_VERIFY } from '../../modules/biomount/verify/main'

workflow UTILS_BIOMOUNT {
    take:
    evidence
    export_crate

    main:
    // Preserve the local three-path interface. Direct module users supply a meta map.
    def tagged = evidence.map { baseline, current, rules -> tuple([id: 'review'], baseline, current, rules) }
    BIOMOUNT_VERIFY(tagged, export_crate)

    emit:
    proof = BIOMOUNT_VERIFY.out.proof.map { meta, result -> result }
    summary = BIOMOUNT_VERIFY.out.summary.map { meta, result -> result }
    receipt = BIOMOUNT_VERIFY.out.receipt.map { meta, result -> result }
    versions = BIOMOUNT_VERIFY.out.versions
}
