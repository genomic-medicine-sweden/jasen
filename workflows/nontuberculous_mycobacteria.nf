#!/usr/bin/env nextflow

nextflow.enable.dsl=2

include { ntmprofiler           } from '../modules/nf-core/ntmprofiler/main.nf'
include { CALL_ASSEMBLY         } from '../subworkflows/assembly.nf'
include { CALL_POSTPROCESSING   } from '../subworkflows/postprocessing.nf'
include { CALL_PREPROCESSING    } from '../subworkflows/preprocessing.nf'
include { CALL_QUALITY_CONTROL  } from '../subworkflows/quality_control.nf'
include { CALL_RELATEDNESS      } from '../subworkflows/relatedness.nf'

workflow CALL_NONTUBERCULOUS_MYCOBACTERIA {
    // set input data
    input_samples           = file(params.csv, checkIfExists: true)

    // databases
    gambit_db               = params.gambit_db              ? file(params.gambit_db, checkIfExists: true)               : Channel.value([])
    kraken_db               = params.kraken_db              ? file(params.kraken_db, checkIfExists: true)               : Channel.value([])

    // schemas and values
    assay                   = params.assay                  ? params.assay                                              : Channel.value([])
    hostile_dir             = params.hostile_dir            ? file(params.hostile_dir, checkIfExists: true)             : Channel.value([])
    hostile_idx             = params.hostile_idx            ? params.hostile_idx                                        : Channel.value([])
    platform                = params.platform               ? params.platform                                           : Channel.value([])
    release_life_cycle      = params.release_life_cycle     ? params.release_life_cycle                                 : Channel.value([])
    species_dir             = params.species_dir            ? params.species_dir                                        : Channel.value([])

    main:

    CALL_PREPROCESSING (
        assay,
        hostile_dir,
        hostile_idx,
        input_samples,
        platform,
        release_life_cycle
    )

    CALL_ASSEMBLY (
        CALL_PREPROCESSING.out.reads
    )

    CALL_QUALITY_CONTROL (
        Channel.value([]),
        gambit_db,
        kraken_db,
        Channel.value([]),
        Channel.value([]),
        Channel.value([]),
        CALL_ASSEMBLY.out.assembly,
        CALL_PREPROCESSING.out.sample_id,
        CALL_PREPROCESSING.out.reads
    )

    CALL_RELATEDNESS (
        CALL_ASSEMBLY.out.assembly,
        CALL_PREPROCESSING.out.reads
    )

    ntmprofiler(CALL_PREPROCESSING.out.reads)

    CALL_PREPROCESSING.out.sample_id
        .map{ sample_id, empty -> [ sample_id, empty, empty ] }
        .set{ ch_profiling_combined_output }

    CALL_PREPROCESSING.out.sample_id
        .map{ sample_id, empty -> [ sample_id, empty, empty, empty, empty, empty, empty, empty, empty, empty, empty, empty ] }
        .set{ ch_screening_combined_output }

    CALL_PREPROCESSING.out.sample_id
        .map{ sample_id, empty -> [ sample_id, empty, empty, empty, empty, empty, empty, empty, empty ] }
        .set{ ch_typing_combined_output }

    CALL_POSTPROCESSING (
        Channel.value([]),
        Channel.value([]),
        Channel.value([]),
        Channel.value([]),
        species_dir,
        CALL_PREPROCESSING.out.combined_output,
        ch_profiling_combined_output,
        CALL_QUALITY_CONTROL.out.combined_output,
        CALL_RELATEDNESS.out.combined_output,
        ch_screening_combined_output,
        CALL_PREPROCESSING.out.seqrun_meta,
        ch_typing_combined_output,
        CALL_PREPROCESSING.out.sample_id
    )

    emit:
    cdm             = CALL_POSTPROCESSING.out.cdm               // channel: [ path(txt) ]
    ntmprofiler     = ntmprofiler.out.json                      // channel: [ val(meta), path(json) ]
    yaml            = CALL_POSTPROCESSING.out.yaml              // channel: [ path(yaml) ]
}

workflow.onComplete {

    def msg = """\
        Pipeline execution summary
        ---------------------------
        Completed at: ${workflow.complete}
        Duration    : ${workflow.duration}
        Success     : ${workflow.success}
        scriptFile  : ${workflow.scriptFile}
        workDir     : ${workflow.workDir}
        csv         : ${params.csv}
        exit status : ${workflow.exitStatus}
        errorMessage: ${workflow.errorMessage}
        errorReport :
        """
        .stripIndent()
    def error = """\
        ${workflow.errorReport}
        """
        .stripIndent()

    if (params.log_file_dir) {
        def base = file(params.csv).getBaseName()
        def logFile = file(params.log_file_dir).resolve(base + ".complete")
        logFile.text = msg
        logFile.append(error)
    }
}
