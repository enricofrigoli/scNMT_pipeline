# rule all:
#     input:
#         #join(config['outdir'], f'biscuit/p1_A1/p1_A1_HCG.bed') # test pipeline for one sample
#         #[join(config['outidr'], f'biscuit/{sample}/{sample}_HCG.bed') for sn in metadata.index]
#         join(config['outdir'], 'methscan/VMR_matrices'),
#         multiext(join(config['outdir'], f'qc_plots/{config['dataset']}'), '_CpG_count_vs_meth_frac.png')


# htslib creates a FASTA index beside its input; stage it inside the results tree.
rule prepare_biscuit_reference:
    input:
        ancient(config['reference']['genome'])
    output:
        genome = join(config['outdir'], 'reference/genome.fa'),
        fai = join(config['outdir'], 'reference/genome.fa.fai')
    threads: 1
    resources:
        mem_mb=4000,
        walltime=60
    conda: '../envs/biscuit.yaml'
    shell:
        '''
        ln -sf {input:q} {output.genome:q}
        samtools faidx {output.genome:q}
        '''


if not config['reference'].get('biscuit_index'):
    rule prepare_biscuit_index:
        input:
            ancient(rules.prepare_biscuit_reference.output.genome)
        output:
            directory(join(config['outdir'], 'reference/biscuit_index'))
        params:
            prefix = config['biscuit_index_prefix'],
            alg = config['biscuit_index_alg']
        log: join(config['outdir'], 'reference/biscuit_index.log')
        # biscuit index is single-threaded and builds the parent and daughter
        # indexes one after the other, so a whole genome takes hours.
        threads: 1
        resources:
            mem_mb=32000,
            walltime=1440
        conda: '../envs/biscuit.yaml'
        shell:
            '''
            mkdir -p {output:q}
            biscuit index {input:q} -p {params.prefix:q} {params.alg} > {log:q} 2>&1
            '''


rule trim_adaptors:
    input:
        read1 = ancient(lambda wildcards: fqid_to_reads[wildcards.fqid]['read1']),
        read2 = ancient(lambda wildcards: fqid_to_reads[wildcards.fqid]['read2'])
    output:
        read1 = temp(join(config['outdir'], 'biscuit/{sample}/{fqid}_R1_val_1.fq.gz')),
        read2 = temp(join(config['outdir'], 'biscuit/{sample}/{fqid}_R2_val_2.fq.gz')),
        report1 = join(config['outdir'], 'biscuit/{sample}/{fqid}_R1.fastq.gz_trimming_report.txt'),
        report2 = join(config['outdir'], 'biscuit/{sample}/{fqid}_R2.fastq.gz_trimming_report.txt')
    params:
        outdir = join(config['outdir'], 'biscuit/{sample}')
    threads: 2
    resources:
        mem_mb=4000,
        walltime=120
    log: join(config['outdir'], 'biscuit/{sample}/{fqid}.trim_galore.log')
    conda: '../envs/biscuit.yaml'
    shell:
        'trim_galore --paired {input} --output_dir {params.outdir} 2> {log}'


# BISCUIT accepts one FASTQ pair; keep resequenced runs in identical mate order.
rule merge_trimmed_reads:
    input:
        read1 = lambda wildcards: expand(rules.trim_adaptors.output.read1, sample=wildcards.sample, fqid=sample_to_fqid[wildcards.sample]),
        read2 = lambda wildcards: expand(rules.trim_adaptors.output.read2, sample=wildcards.sample, fqid=sample_to_fqid[wildcards.sample])
    output:
        read1 = temp(join(config['outdir'], 'biscuit/{sample}/merged_R1.fq.gz')),
        read2 = temp(join(config['outdir'], 'biscuit/{sample}/merged_R2.fq.gz'))
    threads: 1
    resources:
        mem_mb=2000,
        walltime=60
    shell:
        '''
        cat {input.read1:q} > {output.read1:q}
        cat {input.read2:q} > {output.read2:q}
        '''


rule align_to_ref:
    input:
        read1 = rules.merge_trimmed_reads.output.read1,
        read2 = rules.merge_trimmed_reads.output.read2,
        index = ancient(config['biscuit_index_inputs'])
    output:
        temp(join(config['outdir'], 'biscuit/{sample}/{sample}.biscuit_aligned.bam'))
    params:
        base = config['biscuit_index_prefix'],
        biscuit_args = config['biscuit_align_args']
    log: join(config['outdir'], 'biscuit/{sample}/{sample}.biscuit_align.log')
    # The two bisulfite indexes of a mammalian genome occupy roughly 11 GB.
    # Peaks depend on read content rather than depth and some cells need about
    # 96 GB, so every retry (--retries) asks for another 48 GB.
    threads: 18
    resources:
        mem_mb=lambda wildcards, attempt: 48000 * attempt,
        walltime=240
    conda: '../envs/biscuit.yaml'
    shell:
        'biscuit align -@ {threads} {params.base:q} {params.biscuit_args} {input.read1:q} {input.read2:q} 2> {log:q} | samtools view -b -o {output:q}'


rule deduplicate_and_sort_bam:
    input:
        bam = rules.align_to_ref.output,
        ref_genome = ancient(rules.prepare_biscuit_reference.output.genome),
        fai = ancient(rules.prepare_biscuit_reference.output.fai)
    output:
        bam = join(config['outdir'], 'biscuit/{sample}/{sample}.dedup_sorted.bam'),
        stats = join(config['outdir'], 'biscuit/{sample}/{sample}.dupsifter.stat')
    log: join(config['outdir'], 'biscuit/{sample}/{sample}.dupsifter.log')
    # dupsifter keeps the reference in memory; samtools sort is not given -@,
    # so it stays on one thread with its default 768 MB buffer.
    threads: 1
    resources:
        mem_mb=8000,
        walltime=120
    conda: '../envs/biscuit.yaml'
    shell:
        'dupsifter {input.ref_genome} {input.bam} -O {output.stats} 2> {log} | samtools sort -o {output.bam}'


# merging is needed when one sample has multiple FASTQ IDs (e.g. when resequenced)
# rule merge_sort_aligned_reads:
#     input:
#         lambda wildcards: [join(config['outdir'], f'biscuit/{{sample}}/{fqid}_R1R2.dedup.bam') for fqid in metadata['DNA FASTQ ID'][wildcards.sample].split(' ')]
#     output:
#         join(config['outdir'], 'biscuit/{sample}/{sample}_DNA.dedup.sorted.bam')
#     conda: '../envs/biscuit.yaml'
#     shell:
#         'samtools cat {input} | samtools sort -o {output}'


rule index_bam:
    input:
        join(config['outdir'], 'biscuit/{sample}/{sample}.dedup_sorted.bam')
    output:
        join(config['outdir'], 'biscuit/{sample}/{sample}.dedup_sorted.bam.bai')
    threads: 1
    resources:
        mem_mb=2000,
        walltime=60
    conda: '../envs/biscuit.yaml'
    shell:
        'samtools index {input}'


rule extract_variants:
    input:
        bam = rules.deduplicate_and_sort_bam.output.bam,
        bai = rules.deduplicate_and_sort_bam.output.bam + '.bai',
        ref_genome = ancient(rules.prepare_biscuit_reference.output.genome),
        fai = ancient(rules.prepare_biscuit_reference.output.fai)
    output:
        vcf = temp(join(config['outdir'], 'biscuit/{sample}/{sample}_variants.vcf.bgz')),
        meth_average = join(config['outdir'], 'biscuit/{sample}/{sample}_meth_average.tsv')
    params:
        biscuit_args = config['biscuit_pileup_args'],
        stats_prefix = join(config['outdir'], 'biscuit/{sample}/{sample}')
    log: join(config['outdir'], 'biscuit/{sample}/{sample}.biscuit_pileup.log')
    threads: 4
    resources:
        mem_mb=12000,
        walltime=240
    conda: '../envs/biscuit.yaml'
    shell:
        'biscuit pileup -@ {threads} -N -w {params.stats_prefix:q} {params.biscuit_args} {input.ref_genome} {input.bam} 2> {log} | bgzip -@ {threads} -o {output.vcf}'


rule extract_methylation:
    input:
        rules.extract_variants.output.vcf
    output:
        hcg = join(config['outdir'], 'biscuit/{sample}/{sample}_HCG.bed'),
        gch = join(config['outdir'], 'biscuit/{sample}/{sample}_GCH.bed')
    log: join(config['outdir'], 'biscuit/{sample}/{sample}.biscuit_vcf2bed.log')
    threads: 1
    resources:
        mem_mb=4000,
        walltime=60
    conda: '../envs/biscuit.yaml'
    shell:
        '''
        biscuit vcf2bed -k 1 -t hcg {input} > {output.hcg} 2>> {log}
        biscuit vcf2bed -k 1 -t gch {input} > {output.gch} 2>> {log}
        '''


# Without a GpC methyltransferase (nome_seq: false) GCG is an ordinary CpG, so
# the CpG beds hold HCG and GCG. The NOMe-mode pileup labels the two contexts
# separately and vcf2bed -t cg matches neither, so both are selected from the
# all-cytosine output, where -e puts the context in column 5.
cpg_bed_mark = 'HCG' if config['nome_seq'] else 'CG'


rule extract_methylation_CG:
    input:
        rules.extract_variants.output.vcf
    output:
        join(config['outdir'], 'biscuit/{sample}/{sample}_CG.bed')
    log: join(config['outdir'], 'biscuit/{sample}/{sample}.biscuit_vcf2bed_CG.log')
    threads: 1
    resources:
        mem_mb=4000,
        walltime=60
    conda: '../envs/biscuit.yaml'
    shell:
        r'''
        biscuit vcf2bed -k 1 -t c -e {input:q} 2>> {log:q} \
            | awk -F '\t' -v OFS='\t' '$5 == "HCG" || $5 == "GCG" {{print $1, $2, $3, $8, $9}}' \
            > {output:q}
        '''


rule prepare_methscan_data_and_rename_columns:
    input:
        expand(
            join(config['outdir'], f'biscuit/{{sample}}/{{sample}}_{cpg_bed_mark}.bed'),
            sample=sample_to_fqid.keys()
        )
    output:
        directory(join(config['outdir'], 'methscan/compact_data'))
    params:
        methscan_args = config['methscan_prepare_args']
    log: join(config['outdir'], 'methscan/methscan_prepare.log')
    # One job reads every cell's CpG bed, so its cost scales with the batch.
    threads: 1
    resources:
        mem_mb=32000,
        walltime=720
    conda: '../envs/methscan.yaml'
    run:
        shell('methscan prepare {params.methscan_args} {input} {output} 2> {log}')
        # rename the columns of methscan data to the original sample names
        cell_stats = pd.read_csv(join(str(output), 'cell_stats.csv'))
        cell_stats['cell_name'] = cell_stats['cell_name'].str.removesuffix(f'_{cpg_bed_mark}')
        cell_stats['cell_name'].to_csv(join(str(output), 'column_header.txt'), header=False, index=False)
        cell_stats.to_csv(join(str(output), 'cell_stats.csv'), index=False)


rule filter_methscan_data:
    input:
        data_dir = rules.prepare_methscan_data_and_rename_columns.output,
        cell_names = config.get('methscan_filter_cell_names', [])
    output:
        directory(join(config['outdir'], 'methscan/filtered_data'))
    params:
        methscan_args = config['methscan_filter_args']
    log: join(config['outdir'], 'methscan/methscan_filter.log')
    threads: 1
    resources:
        mem_mb=32000,
        walltime=240
    conda: '../envs/methscan.yaml'
    shell:
        'methscan filter {params.methscan_args} {input.data_dir} {output} 2> {log}'


rule find_methscan_VMRs:
    input:
        rules.filter_methscan_data.output
    output:
        join(config['outdir'], f'methscan/{config["dataset"]}_VMRs.bed')
    params:
        smooth_args = config['methscan_smooth_args'],
        scan_args = config['methscan_scan_args']
    log: join(config['outdir'], 'methscan/methscan_scan.log')
    conda: '../envs/methscan.yaml'
    # Only methscan scan takes --threads here; smooth runs before it on one core.
    threads: 8
    resources:
        mem_mb=32000,
        walltime=720
    shell:
        '''
        methscan smooth {params.smooth_args} {input} 2>> {log}
        methscan scan {params.scan_args} --threads {threads} {input} {output} 2>> {log}
        '''


rule construct_methscan_matrix:
    input:
        vmrs = rules.find_methscan_VMRs.output,
        data_dir = rules.filter_methscan_data.output
    output:
        directory(join(config['outdir'], 'methscan/VMR_matrices'))
    params:
        methscan_args = config['methscan_matrix_args']
    log: join(config['outdir'], 'methscan/methscan_matrix.log')
    conda: '../envs/methscan.yaml'
    threads: 8
    resources:
        mem_mb=32000,
        walltime=240
    shell:
        'methscan matrix {params.methscan_args} --threads {threads} {input.vmrs} {input.data_dir} {output} 2> {log}'


# Per-cell metric tables. They always run, whatever generate_QC_plots says,
# because the cell metadata and the H5AD carry their columns; QC only adds
# plots and MultiQC on top. They keep their qc_ names and qc/tables/ paths.
qc_dir = join(config['outdir'], 'qc')


rule qc_flagstat:
    input:
        bam = rules.deduplicate_and_sort_bam.output.bam,
        bai = rules.index_bam.output
    output:
        temp(join(config['outdir'], 'biscuit/{sample}/{sample}.flagstat'))
    threads: 1
    resources:
        mem_mb=2000,
        walltime=60
    conda: '../envs/biscuit.yaml'
    shell:
        'samtools flagstat {input.bam:q} > {output:q}'


rule qc_flagstat_metrics:
    input:
        reports = expand(rules.qc_flagstat.output, sample=sample_to_fqid.keys()),
        script = workflow.source_path('../scripts/summarize_flagstat.py')
    output:
        join(qc_dir, 'tables/flagstat_metrics.tsv')
    threads: 1
    resources:
        mem_mb=4000,
        walltime=60
    conda: '../envs/plotting.yaml'
    shell:
        'python3 {input.script:q} {input.reports:q} -o {output:q}'


rule qc_dupsifter_metrics:
    input:
        stats = expand(
            rules.deduplicate_and_sort_bam.output.stats, sample=sample_to_fqid.keys()
        ),
        script = workflow.source_path('../scripts/summarize_dupsifter.py')
    output:
        join(qc_dir, 'tables/dupsifter_metrics.tsv')
    threads: 1
    resources:
        mem_mb=4000,
        walltime=60
    conda: '../envs/plotting.yaml'
    shell:
        'python3 {input.script:q} {input.stats:q} -o {output:q}'


# HCH is the only cytosine class that is neither CpG nor GpC, so it is the one
# conversion estimate the NOMe-seq GpC label cannot inflate. GpC methylation is
# read from the GCH beds: BISCUIT's own GC average also counts GCG, whose
# CpG methylation would make unlabelled cells look labelled.
rule qc_conversion_metrics:
    input:
        averages = expand(
            rules.extract_variants.output.meth_average, sample=sample_to_fqid.keys()
        ),
        gch = expand(
            rules.extract_methylation.output.gch, sample=sample_to_fqid.keys()
        ) if config['nome_seq'] else [],
        script = workflow.source_path('../scripts/summarize_hch_conversion.py')
    output:
        join(qc_dir, 'tables/conversion_metrics.tsv')
    params:
        # The script reads each <sample>_GCH.bed beside its average table; a
        # list of both file sets would overflow the shell for large batches.
        gpc_option = '--gch' if config['nome_seq'] else '--no-gpc'
    threads: 1
    resources:
        mem_mb=4000,
        walltime=60
    conda: '../envs/plotting.yaml'
    shell:
        'python3 {input.script:q} {input.averages:q} {params.gpc_option} -o {output:q}'


rule qc_per_cell_metrics:
    input:
        tables = [
            rules.qc_conversion_metrics.output,
            rules.qc_dupsifter_metrics.output,
            rules.qc_flagstat_metrics.output,
        ],
        script = workflow.source_path('../scripts/collect_per_cell_metrics.py')
    output:
        join(qc_dir, f'tables/{config["dataset"]}.gDNA.per_cell_metrics_mqc.tsv')
    params:
        section_id = 'gdna_per_cell_metrics',
        section_name = 'gDNA per-cell metrics'
    threads: 1
    resources:
        mem_mb=4000,
        walltime=60
    conda: '../envs/plotting.yaml'
    shell:
        r'''
        python3 {input.script:q} {input.tables:q} \
            --section-id {params.section_id:q} \
            --section-name {params.section_name:q} \
            -o {output:q}
        '''


# Every cell the batch was meant to process, as decided at config time: cells
# excluded by the samples filter are not listed, cells whose FASTQ pairs all
# fell below min_fastq_reads_gDNA are, with that status. A params change (new
# FASTQ, new threshold) rewrites it, and everything that reads it follows.
rule write_cell_inventory:
    output:
        join(qc_dir, 'tables/cell_inventory.tsv')
    params:
        cells = config['cell_inventory']
    threads: 1
    resources:
        mem_mb=2000,
        walltime=10
    run:
        pd.DataFrame(params.cells).to_csv(output[0], sep='\t', index=False)


# One row per cell of the inventory, with the per-cell metrics and Methscan
# statistics joined on and a status saying how far the cell got.
rule build_cell_metadata:
    input:
        inventory = rules.write_cell_inventory.output,
        metrics = rules.qc_per_cell_metrics.output,
        prepared = rules.prepare_methscan_data_and_rename_columns.output,
        filtered = rules.filter_methscan_data.output,
        script = workflow.source_path('../scripts/build_cell_metadata.py')
    output:
        join(config['outdir'], f'{config["dataset"]}.gDNA.cell_metadata.tsv')
    threads: 1
    resources:
        mem_mb=4000,
        walltime=60
    conda: '../envs/plotting.yaml'
    shell:
        r'''
        python3 {input.script:q} {input.inventory:q} \
            --metrics {input.metrics:q} \
            --prepared-stats {input.prepared:q}/cell_stats.csv \
            --filtered-stats {input.filtered:q}/cell_stats.csv \
            -o {output:q}
        '''


rule build_meth_anndata:
    input:
        matrices = rules.construct_methscan_matrix.output,
        metadata = rules.build_cell_metadata.output,
        script = workflow.source_path('../scripts/summarize_methscan_matrix.py')
    output:
        join(config['outdir'], f'{config["dataset"]}.biscuit_methscan.h5ad')
    threads: 1
    resources:
        mem_mb=16000,
        walltime=120
    conda: '../envs/anndata.yaml'
    shell:
        r'''
        python3 {input.script:q} {input.matrices:q}/mean_shrunken_residuals.csv.gz \
            --obs {input.metadata:q} \
            -o {output:q}
        '''
