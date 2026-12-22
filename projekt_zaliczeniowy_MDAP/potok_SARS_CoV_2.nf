// Projekt MDAP - Analiza wariantow genetycznych SARS-CoV-2 w Nextflow
// BioSample: SAMN33344176 (BioProject PRJNA936272)
// Genom referencyjny: SARS-CoV-2 Wuhan-Hu-1, ASM985889v3 (MN908947.3 = NC_045512.2)
//
// Uruchomienie:
//   nextflow run potok_SARS_CoV_2.nf

nextflow.enable.dsl=2

// Parametry potoku (mozna je zmienic przy uruchomieniu, np. --threads 2)
params.reads = 'input/*_{1,2}.fastq.gz'
params.genome = 'references/Sars_cov_2.ASM985889v3.dna.toplevel.fa'
params.outdir = 'output_nextflow'
params.threads = 4
params.multiqc_title = 'SARS-CoV-2_SAMN33344176'
params.multiqc_comment = 'Analiza wariantow SARS-CoV-2, BioSample SAMN33344176'


// Kontrola jakosci surowych odczytow:
process FASTQC {
    tag "$sample_id"
    publishDir "$params.outdir/fastqc_raw", mode: 'copy'
    container 'biocontainers/fastqc:v0.11.9_cv8'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path('*_fastqc.zip'), emit: fastqc_zip
    path '*_fastqc.html', emit: fastqc_html

    script:
    """
    fastqc ${reads} -o . -t $params.threads
    """
}


// Przycinanie i filtrowanie odczytow, usuwanie sekwencji adaptorow:
process FASTP {
    tag "$sample_id"
    publishDir "$params.outdir/trimmed", mode: 'copy'
    container 'biocontainers/fastp:v0.20.1_cv1'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path('*_trimmed.fastq.gz'), emit: trimmed_reads
    path '*_fastp.json', emit: fastp_json
    path '*_fastp.html', emit: fastp_html

    script:
    """
    fastp -i ${reads[0]} -I ${reads[1]} \\
          -o ${sample_id}_1_trimmed.fastq.gz -O ${sample_id}_2_trimmed.fastq.gz \\
          --detect_adapter_for_pe \\
          -h ${sample_id}_fastp.html -j ${sample_id}_fastp.json \\
          -w $params.threads
    """
}


// Ponowna kontrola jakosci po przycinaniu:
process FASTQC_TRIMMED {
    tag "$sample_id"
    publishDir "$params.outdir/fastqc_trimmed", mode: 'copy'
    container 'biocontainers/fastqc:v0.11.9_cv8'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path('*_fastqc.zip'), emit: fastqc_zip
    path '*_fastqc.html', emit: fastqc_html

    script:
    """
    fastqc ${reads} -o . -t $params.threads
    """
}


// Przygotowanie genomu referencyjnego - indeks BWA:
process BWA_INDEX {
    tag 'bwa_index'
    publishDir "$params.outdir/references", mode: 'copy'
    container 'biocontainers/bwa:v0.7.17_cv1'

    input:
    path genome

    output:
    tuple path(genome), path("${genome}.*"), emit: index

    script:
    """
    bwa index ${genome}
    """
}


// Przygotowanie genomu referencyjnego - indeks FASTA (potrzebny do wykrywania wariantow):
process SAMTOOLS_FAIDX {
    tag 'samtools_faidx'
    publishDir "$params.outdir/references", mode: 'copy'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    path genome

    output:
    tuple path(genome), path("${genome}.fai"), emit: fai

    script:
    """
    samtools faidx ${genome}
    """
}


// Mapowanie przycietych odczytow do genomu referencyjnego:
process BWA_MEM {
    tag "$sample_id"
    container 'biocontainers/bwa:v0.7.17_cv1'

    input:
    tuple val(sample_id), path(reads)
    tuple path(genome), path(index)

    output:
    tuple val(sample_id), path("${sample_id}.sam"), emit: sam

    script:
    """
    bwa mem -t $params.threads \\
            -R '@RG\\tID:${sample_id}\\tSM:${sample_id}' \\
            ${genome} ${reads[0]} ${reads[1]} > ${sample_id}.sam
    """
}


// Sortowanie odczytow wedlug pozycji w genomie i zapis w formacie BAM:
process SAMTOOLS_SORT {
    tag "$sample_id"
    publishDir "$params.outdir/bam", mode: 'copy'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(sample_id), path(sam)

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), emit: bam

    script:
    """
    samtools sort -@ $params.threads -o ${sample_id}.sorted.bam ${sam}
    """
}


// Indeksowanie posortowanego pliku BAM:
process SAMTOOLS_INDEX {
    tag "$sample_id"
    publishDir "$params.outdir/bam", mode: 'copy'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path(bam), path("${bam}.bai"), emit: bam_bai

    script:
    """
    samtools index ${bam}
    """
}


// Statystyki mapowania (ile odczytow zmapowano do genomu):
process SAMTOOLS_FLAGSTAT {
    tag "$sample_id"
    publishDir "$params.outdir/stats", mode: 'copy'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(sample_id), path(bam)

    output:
    path "${sample_id}_flagstat.txt", emit: flagstat

    script:
    """
    samtools flagstat ${bam} > ${sample_id}_flagstat.txt
    """
}


// Ocena pokrycia genomu (podsumowanie i glebokosc dla kazdej pozycji):
process SAMTOOLS_COVERAGE {
    tag "$sample_id"
    publishDir "$params.outdir/stats", mode: 'copy'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    path "${sample_id}_coverage.txt", emit: coverage
    path "${sample_id}_depth.txt", emit: depth

    script:
    """
    samtools coverage ${bam} > ${sample_id}_coverage.txt
    samtools depth -a ${bam} > ${sample_id}_depth.txt
    """
}


// Detekcja wariantow (SNP i indele) wzgledem genomu referencyjnego:
process BCFTOOLS_CALL {
    tag "$sample_id"
    publishDir "$params.outdir/variants", mode: 'copy'
    container 'quay.io/biocontainers/bcftools:1.20--h8b25389_0'

    input:
    tuple val(sample_id), path(bam), path(bai)
    tuple path(genome), path(fai)

    output:
    tuple val(sample_id), path("${sample_id}.vcf.gz"), emit: vcf

    script:
    """
    bcftools mpileup -f ${genome} --max-depth 10000 -a AD,DP -Ou ${bam} | \\
    bcftools call -mv --ploidy 1 -Oz -o ${sample_id}.vcf.gz
    """
}


// Statystyki wykrytych wariantow:
process BCFTOOLS_STATS {
    tag "$sample_id"
    publishDir "$params.outdir/variants", mode: 'copy'
    container 'quay.io/biocontainers/bcftools:1.20--h8b25389_0'

    input:
    tuple val(sample_id), path(vcf)

    output:
    path "${sample_id}_bcftools_stats.txt", emit: stats

    script:
    """
    bcftools stats ${vcf} > ${sample_id}_bcftools_stats.txt
    """
}


// Zbiorczy raport ze wszystkich etapow:
process MULTIQC {
    tag "multiqc"
    publishDir "$params.outdir/multiqc", mode: 'copy'
    container 'quay.io/biocontainers/multiqc:1.25.1--pyhdfd78af_0'

    input:
    path qc_files

    output:
    path '*multiqc_report.html', emit: multiqc_report
    path '*multiqc_report_data', emit: multiqc_data

    script:
    """
    multiqc . --title \'$params.multiqc_title\' --comment \'$params.multiqc_comment\'
    """
}


workflow {
    log.info """\
    ==============================================
     W A R I A N T Y   S A R S - C o V - 2
    ==============================================
    reads           : ${params.reads}
    genome          : ${params.genome}
    outdir          : ${params.outdir}
    threads         : ${params.threads}
    multiqc_title   : ${params.multiqc_title}
    """
    .stripIndent()

    // Kanaly wejsciowe
    reads_ch = Channel.fromFilePairs(params.reads, checkIfExists: true)
    genome_ch = Channel.value(file(params.genome, checkIfExists: true))

    // Etap 2: kontrola jakosci, przycinanie i filtrowanie odczytow
    FASTQC(reads_ch)
    FASTP(reads_ch)
    FASTQC_TRIMMED(FASTP.out.trimmed_reads)

    // Etap 3: przygotowanie genomu referencyjnego (indeksowanie)
    BWA_INDEX(genome_ch)
    SAMTOOLS_FAIDX(genome_ch)

    // Etap 4: mapowanie, sortowanie i indeksowanie BAM, ocena pokrycia
    BWA_MEM(FASTP.out.trimmed_reads, BWA_INDEX.out.index)
    SAMTOOLS_SORT(BWA_MEM.out.sam)
    SAMTOOLS_INDEX(SAMTOOLS_SORT.out.bam)
    SAMTOOLS_FLAGSTAT(SAMTOOLS_SORT.out.bam)
    SAMTOOLS_COVERAGE(SAMTOOLS_INDEX.out.bam_bai)

    // Etap 5: identyfikacja wariantow
    BCFTOOLS_CALL(SAMTOOLS_INDEX.out.bam_bai, SAMTOOLS_FAIDX.out.fai)
    BCFTOOLS_STATS(BCFTOOLS_CALL.out.vcf)

    // Raport zbiorczy MultiQC
    multiqc_ch = FASTQC.out.fastqc_zip.map { it[1] }
        .mix(FASTQC_TRIMMED.out.fastqc_zip.map { it[1] })
        .mix(FASTP.out.fastp_json)
        .mix(SAMTOOLS_FLAGSTAT.out.flagstat)
        .mix(BCFTOOLS_STATS.out.stats)
        .collect()
    MULTIQC(multiqc_ch)
}
