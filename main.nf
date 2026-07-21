#!/usr/bin/env nextflow

nextflow.enable.dsl=2

include { PTATO } from './workflows/PTATO.nf'


def getLogo() {
    def logo_file = file("${projectDir}/assets/vanboxtel_ascii.txt")
    if ( !logo_file.exists() ) {
        return "" // Return nothing if the file is missing so it doesn't crash
    }
    def raw_logo = logo_file.text
    return "${raw_logo}"
}

def startupHeader() {
    return """\
${getLogo()}
 ==================================================
 Pipeline : My Nextflow Pipeline
 Version  : 0.0.1
 Profile  : ${workflow.profile}
 Run Name : ${workflow.runName}
 ==================================================
"""
}

workflow {
    log.info startupHeader()
    PTATO()
}
