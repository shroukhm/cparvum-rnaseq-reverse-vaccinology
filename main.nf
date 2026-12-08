#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
========================================================================================
    C. parvum dual RNA-seq pipeline  --  BioProject PRJNA1011005
----------------------------------------------------------------------------------------
    in vitro  : HCT-8 (human)  + C. parvum IIdA20G1-HLJ   -> mapped to GRCh38
    in vivo   : GKO mouse ileum / colon + C. parvum       -> mapped to GRCm39
    all samples are additionally mapped to the C. parvum genome (parasite arm)

    Tools (follows Li et al. 2024, Commun Biol 7:1175, with modern replacements):
      FastQC  -> fastp (trim) -> FastQC -> STAR -> featureCounts -> DESeq2 -> MultiQC
========================================================================================
*/

/*
========================================================================================
    WORKFLOW
========================================================================================
*/

workflow {

    log.info """
=========================================================================
 C.parvum_Project :: dual RNA-seq (host + parasite)
=========================================================================
 samplesheet      : ${params.samplesheet}
 outdir           : ${params.outdir}
 setting filter   : ${params.only_setting}
 host arm         : ${params.run_host}
 parasite arm     : ${params.run_parasite}
 differential expr: ${params.run_deseq2}
 trimmer          : ${params.trimmer}
=========================================================================
"""

    /* ------------------------------------------------------------------
       0. Sample sheet -> meta maps
       ------------------------------------------------------------------ */
    ch_samples = Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            [
                id             : row.sample_id,
                run            : row.run,
                setting        : row.setting,
                host           : row.host,
                condition      : row.condition,
                time_h         : row.time_h,
                tissue         : row.tissue,
                replicate      : row.replicate,
                host_rnaseq    : ((row.host_rnaseq     ?: 'true').trim().toLowerCase() == 'true'),
                parasite_rnaseq: ((row.parasite_rnaseq ?: 'true').trim().toLowerCase() == 'true'),
                fastq_1        : (row.fastq_1 ?: '').trim(),
                fastq_2        : (row.fastq_2 ?: '').trim()
            ]
        }
        .filter { meta -> params.only_setting == 'all' || meta.setting == params.only_setting }

    /* ------------------------------------------------------------------
       1. FASTQ acquisition : local files if given, otherwise SRA
       ------------------------------------------------------------------ */
    ch_samples
        .branch { meta ->
            local: meta.fastq_1 != '' && meta.fastq_2 != ''
            sra  : true
        }
        .set { ch_input }

    ch_local = ch_input.local.map { meta ->
        tuple(meta, [ file(meta.fastq_1, checkIfExists: true), file(meta.fastq_2, checkIfExists: true) ])
    }

    SRA_DOWNLOAD( ch_input.sra )

    ch_raw = ch_local.mix( SRA_DOWNLOAD.out.reads )

    /* ------------------------------------------------------------------
       2. QC + trimming
       ------------------------------------------------------------------ */
    FASTQC_RAW( ch_raw )

    if ( params.trimmer == 'fastp' ) {
        TRIM_FASTP( ch_raw )
        ch_trimmed  = TRIM_FASTP.out.reads
        ch_trim_log = TRIM_FASTP.out.log
    }
    else {
        TRIM_GALORE( ch_raw )
        ch_trimmed  = TRIM_GALORE.out.reads
        ch_trim_log = TRIM_GALORE.out.log
    }

    FASTQC_TRIM( ch_trimmed )

    /* ------------------------------------------------------------------
       3. HOST ARM : human (in vitro) and mouse (in vivo)
       ------------------------------------------------------------------ */
    ch_host_bam       = Channel.empty()
    ch_host_starlog   = Channel.empty()
    ch_host_fc_log    = Channel.empty()
    ch_host_matrices  = Channel.empty()
    ch_host_samstats  = Channel.empty()

    if ( params.run_host ) {

        // species actually present in the (filtered) sample sheet
        ch_host_species = ch_samples
            .filter { meta -> meta.host_rnaseq }
            .map    { meta -> meta.host }
            .unique()

        // (species, fasta, gtf, prebuilt_index_or_null)
        ch_host_refdef = ch_host_species.map { sp ->
            def r = params.refs[ sp ]
            if ( r == null ) {
                throw new IllegalArgumentException(
                    "No reference block defined for host '${sp}' in nextflow.config (params.refs.${sp})")
            }
            tuple( sp,
                   file(r.fasta, checkIfExists: true),
                   file(r.gtf,   checkIfExists: true),
                   r.star_index ? file(r.star_index, checkIfExists: true) : null )
        }

        ch_host_refdef
            .branch { sp, fasta, gtf, idx ->
                ready: idx != null
                build: true
            }
            .set { ch_host_ref }

        STAR_INDEX_HOST( ch_host_ref.build.map { sp, fasta, gtf, idx -> tuple(sp, fasta, gtf) } )

        ch_host_index = STAR_INDEX_HOST.out.index
            .mix( ch_host_ref.ready.map { sp, fasta, gtf, idx -> tuple(sp, idx) } )

        ch_host_gtf = ch_host_species.map { sp -> tuple( sp, file(params.refs[sp].gtf, checkIfExists: true) ) }

        // (species, index, gtf)  -> small, re-usable lookup channel
        ch_host_ref_bundle = ch_host_index.join( ch_host_gtf )

        ch_host_align_in = ch_trimmed
            .filter { meta, reads -> meta.host_rnaseq }
            .map    { meta, reads -> tuple(meta.host, meta, reads) }
            .combine( ch_host_ref_bundle, by: 0 )
            .map    { sp, meta, reads, index, gtf -> tuple(meta, reads, index, gtf) }

        STAR_ALIGN_HOST( ch_host_align_in.map { meta, reads, index, gtf -> tuple(meta, reads, index) } )

        SAMTOOLS_STATS_HOST( STAR_ALIGN_HOST.out.bam )

        ch_host_fc_in = STAR_ALIGN_HOST.out.bam
            .join( STAR_ALIGN_HOST.out.readspergene )
            .map { meta, bam, bai, rpg -> tuple(meta.host, meta, bam, rpg) }
            .combine( ch_host_gtf, by: 0 )
            .map { sp, meta, bam, rpg, gtf -> tuple(meta, bam, rpg, gtf) }

        FEATURECOUNTS_HOST( ch_host_fc_in )

        // one count matrix per species
        ch_host_merge_in = FEATURECOUNTS_HOST.out.counts
            .map { meta, txt, summary -> tuple(meta.host, txt) }
            .groupTuple()

        MERGE_COUNTS_HOST( ch_host_merge_in )

        ch_host_bam      = STAR_ALIGN_HOST.out.bam
        ch_host_starlog  = STAR_ALIGN_HOST.out.log_final
        ch_host_fc_log   = FEATURECOUNTS_HOST.out.counts.map { meta, txt, summary -> summary }
        ch_host_matrices = MERGE_COUNTS_HOST.out.counts
        ch_host_samstats = SAMTOOLS_STATS_HOST.out.flagstat
            .mix( SAMTOOLS_STATS_HOST.out.idxstats )
    }

    /* ------------------------------------------------------------------
       4. PARASITE ARM : all samples vs C. parvum genome
       ------------------------------------------------------------------ */
    ch_para_starlog  = Channel.empty()
    ch_para_fc_log   = Channel.empty()
    ch_para_matrices = Channel.empty()

    if ( params.run_parasite ) {

        def pr = params.refs.cparvum

        ch_para_gff = Channel.value( file(pr.gff, checkIfExists: true) )
        GFF3_TO_GTF( ch_para_gff )
        ch_para_gtf = GFF3_TO_GTF.out.gtf

        if ( pr.star_index ) {
            ch_para_index = Channel.value( tuple('cparvum', file(pr.star_index, checkIfExists: true)) )
        }
        else {
            STAR_INDEX_PARASITE(
                Channel.value( tuple('cparvum', file(pr.fasta, checkIfExists: true)) ).combine( ch_para_gtf )
            )
            ch_para_index = STAR_INDEX_PARASITE.out.index
        }

        ch_para_align_in = ch_trimmed
            .filter { meta, reads -> meta.parasite_rnaseq }
            .combine( ch_para_index.map { sp, idx -> idx } )

        STAR_ALIGN_PARASITE( ch_para_align_in )

        ch_para_fc_in = STAR_ALIGN_PARASITE.out.bam
            .join( STAR_ALIGN_PARASITE.out.readspergene )
            .map { meta, bam, bai, rpg -> tuple(meta, bam, rpg) }
            .combine( ch_para_gtf )

        FEATURECOUNTS_PARASITE( ch_para_fc_in )

        MERGE_COUNTS_PARASITE(
            FEATURECOUNTS_PARASITE.out.counts
                .map { meta, txt, summary -> tuple('cparvum', txt) }
                .groupTuple()
        )

        PARASITE_BURDEN(
            STAR_ALIGN_PARASITE.out.log_final
                .map { meta, log -> "${meta.id}\t${meta.setting}\t${meta.condition}\t${log.name}" }
                .collectFile(name: 'burden_manifest.tsv', newLine: true, sort: true),
            STAR_ALIGN_PARASITE.out.log_final.map { meta, log -> log }.collect()
        )

        ch_para_starlog  = STAR_ALIGN_PARASITE.out.log_final
        ch_para_fc_log   = FEATURECOUNTS_PARASITE.out.counts.map { meta, txt, summary -> summary }
        ch_para_matrices = MERGE_COUNTS_PARASITE.out.counts
    }

    /* ------------------------------------------------------------------
       5. Differential expression (Host and Parasite)
       ------------------------------------------------------------------ */
    ch_deseq_jobs = Channel.empty()

    if ( params.run_deseq2 ) {

        if ( params.run_host && params.run_deseq2_host ) {
            ch_host_jobs = ch_host_matrices.map { sp, counts, tpm, fpkm ->
                def analysis_id        = (sp == 'human') ? 'host_human' : 'host_mouse'
                def setting            = (sp == 'human') ? 'in_vitro'   : 'in_vivo'
                def ref                = (sp == 'human') ? params.invitro_reference_level : params.invivo_reference_level
                def exclude_sporozoite = false
                tuple(analysis_id, sp, setting, counts, ref, exclude_sporozoite)
            }
            ch_deseq_jobs = ch_deseq_jobs.mix( ch_host_jobs )
        }

        if ( params.run_parasite && params.run_deseq2_parasite ) {
            // 1. Parasite in vitro with 3hpi baseline (n=4 per group, sporozoite excluded)
            ch_para_3h = ch_para_matrices.map { sp, counts, tpm, fpkm ->
                tuple('cparvum_invitro_ref_3hpi', sp, 'in_vitro', counts, params.cp_invitro_ref_timecourse, true)
            }
            // 2. Parasite in vitro with pure sporozoite baseline (sporozoite vs intracellular stages)
            ch_para_spz = ch_para_matrices.map { sp, counts, tpm, fpkm ->
                tuple('cparvum_invitro_ref_sporozoite', sp, 'in_vitro', counts, params.cp_invitro_ref_sporozoite, false)
            }
            // 3. Parasite in vivo (ileum vs colon)
            ch_para_invivo = ch_para_matrices.map { sp, counts, tpm, fpkm ->
                tuple('cparvum_invivo', sp, 'in_vivo', counts, params.cp_invivo_reference_level, false)
            }

            if ( params.only_setting == 'in_vitro' ) {
                ch_deseq_jobs = ch_deseq_jobs.mix( ch_para_3h ).mix( ch_para_spz )
            } else if ( params.only_setting == 'in_vivo' ) {
                ch_deseq_jobs = ch_deseq_jobs.mix( ch_para_invivo )
            } else {
                ch_deseq_jobs = ch_deseq_jobs.mix( ch_para_3h ).mix( ch_para_spz ).mix( ch_para_invivo )
            }
        }

        DESEQ2( ch_deseq_jobs, file(params.samplesheet) )
    }

    /* ------------------------------------------------------------------
       6. MultiQC
       ------------------------------------------------------------------ */
    ch_multiqc = FASTQC_RAW.out.zip
        .mix( FASTQC_TRIM.out.zip )
        .mix( ch_trim_log )
        .mix( ch_host_starlog.map  { meta, log -> log } )
        .mix( ch_para_starlog.map  { meta, log -> log } )
        .mix( ch_host_fc_log )
        .mix( ch_para_fc_log )
        .mix( ch_host_samstats )
        .collect()

    MULTIQC( ch_multiqc )
}

/*
========================================================================================
    PROCESSES -- input / QC / trimming
========================================================================================
*/

process SRA_DOWNLOAD {
    tag    "${meta.id}|${meta.run}"
    label  'process_download'
    storeDir "${params.sra_cache}/${meta.run}"

    input:
    val meta

    output:
    tuple val(meta), path("${meta.run}_{1,2}.fastq.gz"), emit: reads

    script:
    """
    module load ${params.modules.sra}

    prefetch --max-size ${params.sra_max_size} -O . ${meta.run}

    fasterq-dump ${meta.run}/${meta.run}.sra \\
        --split-3 \\
        --threads ${task.cpus} \\
        --temp . \\
        --outdir .

    if [ ! -s ${meta.run}_1.fastq ] || [ ! -s ${meta.run}_2.fastq ]; then
        echo "ERROR: ${meta.run} did not yield paired FASTQ files" >&2
        exit 1
    fi

    gzip -f ${meta.run}_1.fastq &
    gzip -f ${meta.run}_2.fastq &
    wait

    rm -rf ${meta.run}/ ${meta.run}.sra
    """
}

process FASTQC_RAW {
    tag   "${meta.id}"
    label 'process_qc'
    publishDir "${params.outdir}/01_qc/fastqc_raw", mode: 'copy', pattern: '*.html'

    input:
    tuple val(meta), path(reads)

    output:
    path "*.zip" , emit: zip
    path "*.html", emit: html

    script:
    """
    module load ${params.modules.fastqc}
    fastqc -t ${task.cpus} --quiet ${reads}
    """
}

process TRIM_FASTP {
    tag   "${meta.id}"
    label 'process_trim'
    publishDir "${params.outdir}/02_trimmed/fastp", mode: 'copy', pattern: '*.{json,html}'
    publishDir "${params.outdir}/02_trimmed/fastq", mode: 'copy', pattern: '*.fastq.gz', enabled: params.publish_trimmed_fastq

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_trim_{1,2}.fastq.gz"), emit: reads
    path "${meta.id}.fastp.json"                           , emit: log
    path "${meta.id}.fastp.html"

    script:
    """
    module load ${params.modules.fastp}

    fastp \\
        -i ${reads[0]} -I ${reads[1]} \\
        -o ${meta.id}_trim_1.fastq.gz -O ${meta.id}_trim_2.fastq.gz \\
        --detect_adapter_for_pe \\
        --trim_poly_g \\
        --cut_front --cut_tail --cut_mean_quality ${params.fastp_cut_mean_quality} \\
        --qualified_quality_phred ${params.fastp_qualified_quality} \\
        --length_required ${params.min_read_length} \\
        --thread ${task.cpus} \\
        --json ${meta.id}.fastp.json \\
        --html ${meta.id}.fastp.html
    """
}

process TRIM_GALORE {
    tag   "${meta.id}"
    label 'process_trim'
    publishDir "${params.outdir}/02_trimmed/trim_galore", mode: 'copy', pattern: '*report.txt'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_trim_{1,2}.fastq.gz"), emit: reads
    path "*report.txt"                                     , emit: log

    script:
    """
    source ${params.conda_profile}
    conda activate ${params.trimgalore_env}

    trim_galore --cores ${task.cpus} --paired --gzip \\
        --length ${params.min_read_length} \\
        --basename ${meta.id} \\
        ${reads[0]} ${reads[1]}

    mv ${meta.id}_val_1.fq.gz ${meta.id}_trim_1.fastq.gz
    mv ${meta.id}_val_2.fq.gz ${meta.id}_trim_2.fastq.gz
    """
}

process FASTQC_TRIM {
    tag   "${meta.id}"
    label 'process_qc'
    publishDir "${params.outdir}/01_qc/fastqc_trimmed", mode: 'copy', pattern: '*.html'

    input:
    tuple val(meta), path(reads)

    output:
    path "*.zip" , emit: zip
    path "*.html", emit: html

    script:
    """
    module load ${params.modules.fastqc}
    fastqc -t ${task.cpus} --quiet ${reads}
    """
}

/*
========================================================================================
    PROCESSES -- references
========================================================================================
*/

process STAR_INDEX_HOST {
    tag   "STAR_index_${species}"
    label 'process_index'
    publishDir "${params.outdir}/00_references", mode: 'copy'

    input:
    tuple val(species), path(fasta), path(gtf)

    output:
    tuple val(species), path("star_index_${species}"), emit: index

    script:
    """
    export PATH="/sc/kzd/home/abdullah/bin:\$PATH"
    mkdir -p star_index_${species}

    STAR --runMode genomeGenerate \\
         --runThreadN ${task.cpus} \\
         --genomeDir star_index_${species} \\
         --genomeFastaFiles ${fasta} \\
         --sjdbGTFfile ${gtf} \\
         --sjdbOverhang ${params.sjdb_overhang} \\
         --limitGenomeGenerateRAM ${params.star_index_ram}
    """
}

process GFF3_TO_GTF {
    tag   "CryptoDB_GFF3_to_GTF"
    label 'process_short'
    publishDir "${params.outdir}/00_references", mode: 'copy'

    input:
    path gff

    output:
    path "cparvum.gtf", emit: gtf

    script:
    """
    python3 ${projectDir}/bin/cryptodb_gff3_to_gtf.py --input ${gff} --output cparvum.gtf
    """
}

process STAR_INDEX_PARASITE {
    tag   "STAR_index_${species}"
    label 'process_index_small'
    publishDir "${params.outdir}/00_references", mode: 'copy'

    input:
    tuple val(species), path(fasta), path(gtf)

    output:
    tuple val(species), path("star_index_${species}"), emit: index

    script:
    """
    export PATH="/sc/kzd/home/abdullah/bin:\$PATH"
    mkdir -p star_index_${species}

    # genomeSAindexNbases must be scaled down for the ~9 Mb C. parvum genome
    GLEN=\$(grep -v '^>' ${fasta} | tr -d '\\n' | wc -c)
    NBASES=\$(awk -v L=\$GLEN 'BEGIN{ n=int(log(L)/log(2)/2 - 1); if(n>14) n=14; if(n<7) n=7; print n }')
    echo "genome length = \$GLEN ; genomeSAindexNbases = \$NBASES"

    STAR --runMode genomeGenerate \\
         --runThreadN ${task.cpus} \\
         --genomeDir star_index_${species} \\
         --genomeFastaFiles ${fasta} \\
         --sjdbGTFfile ${gtf} \\
         --sjdbOverhang ${params.sjdb_overhang} \\
         --genomeSAindexNbases \$NBASES
    """
}

/*
========================================================================================
    PROCESSES -- alignment and quantification
========================================================================================
*/

process STAR_ALIGN_HOST {
    tag   "${meta.id}|${meta.host}"
    label 'process_align'
    publishDir path: { "${params.outdir}/03_alignment/host_${meta.host}" }, mode: 'copy', pattern: '*.{bam,bai}', enabled: params.publish_bam
    publishDir path: { "${params.outdir}/03_alignment/host_${meta.host}/logs" }, mode: 'copy', pattern: '*.out'
    publishDir path: { "${params.outdir}/04_counts/star_genecounts/${meta.host}" }, mode: 'copy', pattern: '*ReadsPerGene.out.tab'

    input:
    tuple val(meta), path(reads), path(index)

    output:
    tuple val(meta), path("${meta.id}.host.bam"), path("${meta.id}.host.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.ReadsPerGene.out.tab")                     , emit: readspergene
    tuple val(meta), path("${meta.id}.Log.final.out")                            , emit: log_final

    script:
    """
    export PATH="/sc/kzd/home/abdullah/bin:\$PATH"
    module load ${params.modules.samtools}

    STAR --genomeDir ${index} \\
         --readFilesIn ${reads[0]} ${reads[1]} \\
         --readFilesCommand zcat \\
         --runThreadN ${task.cpus} \\
         --outFileNamePrefix ${meta.id}. \\
         --outSAMtype BAM SortedByCoordinate \\
         --outSAMattributes NH HI AS nM NM MD \\
         --outSAMstrandField intronMotif \\
         --quantMode GeneCounts \\
         --outFilterType BySJout \\
         --outFilterMultimapNmax ${params.star_multimap_max} \\
         --outFilterMismatchNoverReadLmax 0.04 \\
         --alignSJoverhangMin 8 \\
         --alignSJDBoverhangMin 1 \\
         --alignIntronMin 20 \\
         --alignIntronMax ${params.star_intron_max} \\
         --alignMatesGapMax ${params.star_intron_max} \\
         --limitBAMsortRAM ${params.star_sort_ram}

    mv ${meta.id}.Aligned.sortedByCoord.out.bam ${meta.id}.host.bam
    samtools index -@ ${task.cpus} ${meta.id}.host.bam
    """
}

process STAR_ALIGN_PARASITE {
    tag   "${meta.id}|cparvum"
    label 'process_align_small'
    publishDir "${params.outdir}/03_alignment/parasite", mode: 'copy', pattern: '*.{bam,bai}', enabled: params.publish_bam
    publishDir "${params.outdir}/03_alignment/parasite/logs", mode: 'copy', pattern: '*.out'

    input:
    tuple val(meta), path(reads), path(index)

    output:
    tuple val(meta), path("${meta.id}.cp.bam"), path("${meta.id}.cp.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.cp.ReadsPerGene.out.tab")              , emit: readspergene
    tuple val(meta), path("${meta.id}.cp.Log.final.out")                     , emit: log_final

    script:
    """
    export PATH="/sc/kzd/home/abdullah/bin:\$PATH"
    module load ${params.modules.samtools}

    STAR --genomeDir ${index} \\
         --readFilesIn ${reads[0]} ${reads[1]} \\
         --readFilesCommand zcat \\
         --runThreadN ${task.cpus} \\
         --outFileNamePrefix ${meta.id}.cp. \\
         --outSAMtype BAM SortedByCoordinate \\
         --outSAMattributes NH HI AS nM NM MD \\
         --quantMode GeneCounts \\
         --outFilterType BySJout \\
         --outFilterMultimapNmax ${params.star_multimap_max} \\
         --outFilterMismatchNoverReadLmax 0.04 \\
         --alignIntronMin 10 \\
         --alignIntronMax ${params.cp_intron_max} \\
         --alignMatesGapMax ${params.cp_intron_max} \\
         --limitBAMsortRAM ${params.star_sort_ram}

    mv ${meta.id}.cp.Aligned.sortedByCoord.out.bam ${meta.id}.cp.bam
    samtools index -@ ${task.cpus} ${meta.id}.cp.bam
    """
}

process SAMTOOLS_STATS_HOST {
    tag   "${meta.id}"
    label 'process_qc'
    publishDir "${params.outdir}/01_qc/samtools", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    path "${meta.id}.flagstat", emit: flagstat
    path "${meta.id}.idxstats", emit: idxstats

    script:
    """
    module load ${params.modules.samtools}
    samtools flagstat -@ ${task.cpus} ${bam} > ${meta.id}.flagstat
    samtools idxstats ${bam}              > ${meta.id}.idxstats
    """
}

process FEATURECOUNTS_HOST {
    tag   "${meta.id}|${meta.host}"
    label 'process_count'
    publishDir path: { "${params.outdir}/04_counts/featurecounts/${meta.host}" }, mode: 'copy'

    input:
    tuple val(meta), path(bam), path(rpg), path(gtf)

    output:
    tuple val(meta), path("${meta.id}.featureCounts.txt"), path("${meta.id}.featureCounts.txt.summary"), emit: counts

    script:
    """
    module load ${params.modules.subread}

    # --- infer library strandedness from the STAR ReadsPerGene table ---
    UNS=\$(awk 'NR>4 {s+=\$2} END {print s+0}' ${rpg})
    FWD=\$(awk 'NR>4 {s+=\$3} END {print s+0}' ${rpg})
    REV=\$(awk 'NR>4 {s+=\$4} END {print s+0}' ${rpg})
    STRAND=\$(awk -v f=\$FWD -v r=\$REV 'BEGIN{ if (f > 2*r) print 1; else if (r > 2*f) print 2; else print 0 }')
    echo "strandedness: unstranded=\$UNS forward=\$FWD reverse=\$REV -> -s \$STRAND" > ${meta.id}.strandedness.txt

    featureCounts \\
        -a ${gtf} \\
        -o ${meta.id}.featureCounts.txt \\
        -T ${task.cpus} \\
        -p --countReadPairs \\
        -B -C \\
        -t ${params.fc_feature_type} \\
        -g ${params.fc_attribute} \\
        -s \$STRAND \\
        ${bam}
    """
}

process FEATURECOUNTS_PARASITE {
    tag   "${meta.id}|cparvum"
    label 'process_count'
    publishDir "${params.outdir}/04_counts/featurecounts/cparvum", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(rpg), path(gtf)

    output:
    tuple val(meta), path("${meta.id}.cp.featureCounts.txt"), path("${meta.id}.cp.featureCounts.txt.summary"), emit: counts

    script:
    """
    module load ${params.modules.subread}

    FWD=\$(awk 'NR>4 {s+=\$3} END {print s+0}' ${rpg})
    REV=\$(awk 'NR>4 {s+=\$4} END {print s+0}' ${rpg})
    STRAND=\$(awk -v f=\$FWD -v r=\$REV 'BEGIN{ if (f > 2*r) print 1; else if (r > 2*f) print 2; else print 0 }')

    featureCounts \\
        -a ${gtf} \\
        -o ${meta.id}.cp.featureCounts.txt \\
        -T ${task.cpus} \\
        -p --countReadPairs \\
        -B -C \\
        -t exon \\
        -g gene_id \\
        -s \$STRAND \\
        ${bam}
    """
}

process MERGE_COUNTS_HOST {
    tag   "merge_${species}"
    label 'process_short'
    publishDir path: { "${params.outdir}/05_matrices/${species}" }, mode: 'copy'

    input:
    tuple val(species), path(fc_files)

    output:
    tuple val(species),
          path("${species}_gene_counts.tsv"),
          path("${species}_gene_tpm.tsv"),
          path("${species}_gene_fpkm.tsv"), emit: counts

    script:
    """
    python3 ${projectDir}/bin/merge_featurecounts.py \\
        --prefix ${species}_gene \\
        --strip-suffix .host.bam \\
        ${fc_files}
    """
}

process MERGE_COUNTS_PARASITE {
    tag   "merge_${species}"
    label 'process_short'
    publishDir path: { "${params.outdir}/05_matrices/${species}" }, mode: 'copy'

    input:
    tuple val(species), path(fc_files)

    output:
    tuple val(species),
          path("${species}_gene_counts.tsv"),
          path("${species}_gene_tpm.tsv"),
          path("${species}_gene_fpkm.tsv"), emit: counts

    script:
    """
    python3 ${projectDir}/bin/merge_featurecounts.py \\
        --prefix ${species}_gene \\
        --strip-suffix .cp.bam \\
        ${fc_files}
    """
}

process PARASITE_BURDEN {
    tag   "parasite_burden"
    label 'process_short'
    publishDir "${params.outdir}/05_matrices/cparvum", mode: 'copy'

    input:
    path manifest
    path logs

    output:
    path "parasite_burden.tsv", emit: table

    script:
    """
    python3 ${projectDir}/bin/parasite_burden.py \\
        --manifest ${manifest} \\
        --output parasite_burden.tsv
    """
}

/*
========================================================================================
    PROCESSES -- downstream
========================================================================================
*/

process DESEQ2 {
    tag   "${analysis_id}"
    label 'process_r'
    publishDir path: { "${params.outdir}/06_differential_expression/${analysis_id}" }, mode: 'copy'

    input:
    tuple val(analysis_id), val(species), val(setting), path(counts), val(ref_level), val(exclude_sporozoite)
    path samplesheet

    output:
    tuple val(analysis_id), path("*"), emit: results

    script:
    """
    source ${params.conda_profile}
    conda activate ${params.deseq2_env}

    Rscript ${projectDir}/bin/deseq2_analysis.R \\
        --analysis_id ${analysis_id} \\
        --counts ${counts} \\
        --samplesheet ${samplesheet} \\
        --setting ${setting} \\
        --species ${species} \\
        --reference "${ref_level}" \\
        --exclude_sporozoite ${exclude_sporozoite} \\
        --fdr ${params.deseq2_fdr} \\
        --lfc ${params.deseq2_lfc} \\
        --outdir .
    """
}

process MULTIQC {
    tag   "multiqc"
    label 'process_qc'
    publishDir "${params.outdir}/07_multiqc", mode: 'copy'

    input:
    path '*'

    output:
    path "*.html" , emit: report
    path "*_data" , emit: data

    script:
    """
    source ${params.conda_profile}
    conda activate ${params.multiqc_env}
    multiqc --force --title "C.parvum dual RNA-seq (PRJNA1011005)" .
    """
}

