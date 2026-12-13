// Prints the signature arguments Dioscuri (ext.args2 of label dioscuri_1_1_2) and the PostQC get. Used by
// tests/config/test_signature_set.sh with a run.config that sets params.signature_set.
process DIO {
    label 'dioscuri_1_1_2'
    output: stdout
    script: "echo 'dioscuri: ${task.ext.args2}'"
}
workflow {
    println "postqc: --signature-names ${params.signature_names.call(params.thresholds_ini, params.signature_set).join(',')}"
    DIO().view()
}
