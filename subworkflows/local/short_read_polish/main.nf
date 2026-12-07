/*
 * Short-read polishing of long-read-only assemblies with Polypolish and pypolca.
 */

include { BWA_INDEX } from '../../../modules/nf-core/bwa/index/main'
include { BWA_MEM } from '../../../modules/nf-core/bwa/mem/main'
include { GUNZIP } from '../../../modules/nf-core/gunzip'
include { POLYPOLISH_POLISH } from '../../../modules/nf-core/polypolish/polish/main'
include { PYPOLCA_RUN } from '../../../modules/nf-core/pypolca/run/main'

workflow SHORT_READ_POLISH {
    take:
    ch_assembly
    ch_short_reads

    main:

    // Only assemblies built without short reads are polished. Hybrid and auto
    // assemblies already used short reads during assembly.
    ch_assembly_other = ch_assembly.filter { meta, _assembly -> meta.assembly_type != 'long' }
    ch_assembly_long = ch_assembly.filter { meta, _assembly -> meta.assembly_type == 'long' }

    ch_assembly_by_sample = ch_assembly_long.map { meta, assembly -> [meta.sample, meta, assembly] }
    ch_short_by_sample   = ch_short_reads.map { meta, reads -> [meta.sample, meta, reads] }

    // A sample can have several assemblies. join() matches only one item per
    // key, so the other assemblies would receive no short reads.
    ch_assembly_long_with_short = ch_assembly_by_sample
        .combine(ch_short_by_sample, by: 0)
        .map { _sample, meta, assembly, _short_meta, reads -> [meta, assembly, reads] }

    ch_assembly_samples = ch_assembly_by_sample
        .map { sample, _meta, _assembly -> [sample, true] }
        .groupTuple(by: 0)
        .map { sample, _trues -> [sample, true] }

    ch_samples_without_short = ch_assembly_samples
        .join(
            ch_short_by_sample.map { sample, _meta, _reads -> [sample, true] },
            remainder: true
        )
        .filter { entry -> entry[2] == null }
        .map { entry -> [entry[0], true] }

    ch_assembly_long_without_short = ch_assembly_by_sample
        .combine(ch_samples_without_short, by: 0)
        .map { _sample, meta, assembly, _true -> [meta, assembly] }

    ch_assembly_unpolished = ch_assembly_other.mix(ch_assembly_long_without_short)

    ch_assembly_long_with_short
        .branch { _meta, assembly, _reads ->
            gzip: assembly.name.endsWith('.gz')
            plain: !assembly.name.endsWith('.gz')
        }
        .set { ch_assembly_with_short }

    // Polypolish requires uncompressed FASTA input.
    GUNZIP(
        ch_assembly_with_short.gzip.map { meta, assembly, _reads -> [meta, assembly] }
    )

    ch_assembly_with_short_uncompressed = ch_assembly_with_short.plain.mix(
        GUNZIP.out.gunzip.map { meta, assembly -> [meta.id, meta, assembly] }.join(
            ch_assembly_with_short.gzip.map { meta, _assembly, reads -> [meta.id, reads] }
        ).map { _id, meta, assembly, reads -> [meta, assembly, reads] }
    )

    if (!params.skip_polypolish) {
        ch_assembly_polypolish_input = ch_assembly_with_short_uncompressed.map { meta, assembly, reads ->
            def new_meta = meta.clone()
            new_meta.id = meta.id + '-polypolish'
            [new_meta, assembly, reads]
        }

        BWA_INDEX(
            ch_assembly_polypolish_input.map { meta, assembly, _reads -> [meta, assembly] },
            [],
        )

        // Join the index back by assembly id. Process outputs are not guaranteed
        // to arrive in input order, so never pair index and assembly channels
        // positionally.
        ch_bwa_input = ch_assembly_polypolish_input
            .map { meta, assembly, reads -> [meta.id, meta, assembly, reads] }
            .join(
                BWA_INDEX.out.index.map { meta, index -> [meta.id, index] }
            )
            .flatMap { _id, meta, assembly, reads, index ->
                // Polypolish needs one SAM per read file, and BWA only reports
                // all alignments for single-end or unpaired reads. Align R1 and
                // R2 separately.
                def read_files = reads instanceof List ? reads : [reads]
                read_files.indices.collect { i ->
                    [meta + [read: i + 1], read_files[i], index, assembly]
                }
            }

        ch_bwa_input
            .multiMap { meta, reads, index, assembly ->
                reads: [meta, reads]
                index: [meta, index]
                assembly: [meta, assembly]
            }
            .set { ch_bwa_channels }

        BWA_MEM(
            ch_bwa_channels.reads,
            ch_bwa_channels.index,
            ch_bwa_channels.assembly,
            false,
        )

        // Group SAMs by assembly and sort them so R1 precedes R2.
        ch_sam = BWA_MEM.out.sam
            .map { meta, sam -> [meta.id, meta.read, sam] }
            .groupTuple(by: [0])
            .map { id, read_indices, sams ->
                def ordered = [read_indices, sams]
                    .transpose()
                    .sort { a, b -> a[0] <=> b[0] }
                [id, ordered.collect { pair -> pair[1] }]
            }

        ch_polypolish_input = ch_assembly_polypolish_input
            .map { meta, assembly, _reads -> [meta.id, meta, assembly] }
            .join(ch_sam)
            .map { _id, meta, assembly, sams -> [meta, assembly, sams] }

        ch_polypolish_input
            .multiMap { meta, assembly, sams ->
                fasta: [meta, assembly]
                sams: [meta, sams]
            }
            .set { ch_polypolish_channels }

        POLYPOLISH_POLISH(
            ch_polypolish_channels.fasta,
            ch_polypolish_channels.sams,
            false,
        )

        ch_assembly_for_pypolca = POLYPOLISH_POLISH.out.fasta
            .map { meta, assembly -> [meta.id, meta, assembly] }
            .join(
                ch_assembly_polypolish_input.map { meta, _assembly, reads -> [meta.id, reads] }
            )
            .map { _id, meta, assembly, reads -> [meta, assembly, reads] }
    } else {
        ch_assembly_for_pypolca = ch_assembly_with_short_uncompressed
    }

    if (!params.skip_pypolca) {
        ch_assembly_pypolca_input = ch_assembly_for_pypolca.map { meta, assembly, reads ->
            def new_meta = meta.clone()
            new_meta.id = meta.id + '-pypolca'
            [new_meta, assembly, reads]
        }

        PYPOLCA_RUN(
            ch_assembly_pypolca_input
        )

        ch_assembly_polished = PYPOLCA_RUN.out.polished
    } else {
        ch_assembly_polished = ch_assembly_for_pypolca.map { meta, assembly, _reads -> [meta, assembly] }
    }

    emit:
    assembly = ch_assembly_unpolished.mix(ch_assembly_polished)
}
