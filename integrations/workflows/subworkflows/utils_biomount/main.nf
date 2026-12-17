include { BIOMOUNT_VERIFY } from '../../modules/biomount/verify/main'

workflow UTILS_BIOMOUNT {
    take:
    evidence
    export_crate

    main:
    BIOMOUNT_VERIFY(evidence, export_crate)

    emit:
    proof = BIOMOUNT_VERIFY.out.proof
    summary = BIOMOUNT_VERIFY.out.summary
    receipt = BIOMOUNT_VERIFY.out.receipt
    versions = BIOMOUNT_VERIFY.out.versions
}
