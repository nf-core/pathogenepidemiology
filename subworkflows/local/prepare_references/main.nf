include { WGET as DOWNLOAD_QUERYFASTA } from '../../../modules/nf-core/wget/main'
include { WGET as DOWNLOAD_HOSTFASTA } from '../../../modules/nf-core/wget/main'
include { GUNZIP as GUNZIP_QUERYFASTA } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_HOSTFASTA } from '../../../modules/nf-core/gunzip/main'
include { SAMTOOLS_FAIDX } from '../../../modules/nf-core/samtools/faidx/main'
include { GATK4_CREATESEQUENCEDICTIONARY } from '../../../modules/nf-core/gatk4/createsequencedictionary/main'
include { FIND_CONCATENATE } from '../../../modules/nf-core/find/concatenate/main'
include { FALINT } from '../../../modules/nf-core/falint/main'
include { MINIMAP2_INDEX } from '../../../modules/nf-core/minimap2/index/main'
include { BWAMEM3_INDEX } from '../../../modules/nf-core/bwamem3/index/main'

def localReference(value, option) {
    if (!(value instanceof CharSequence) || value.contains('://') || !(value ==~ /.+\.(fa|fasta|fna)(\.gz)?/)) {
        error("--${option} must be a single local FASTA file (.fa, .fasta or .fna, optionally .gz).")
    }
    def reference = file(value, checkIfExists: true, glob: false)
    if (!reference.isFile()) {
        error("--${option} must be a single file: ${value}")
    }
    // Vendored processes interpolate staged basenames into shell commands.
    if (!(reference.name ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("--${option} basename must start with a letter, digit or underscore and contain only letters, digits, dots, underscores and hyphens: ${reference.name}")
    }
    return tuple([id: reference.baseName], reference)
}

def localGff(value, defaultGff) {
    def path = value == null ? defaultGff : value
    if (!(path instanceof CharSequence) || path.contains('://') || !(path ==~ /.+\.(gff|gff3)/)) {
        error("--gff must be a single local GFF/GFF3 file (.gff or .gff3).")
    }
    def gff = file(path, glob: false)
    if (!gff.isFile() || !java.nio.file.Files.isReadable(gff)) {
        if (value == null) {
            error("Cannot read the bundled GFF: ${path}. Supply a matching local GFF/GFF3 with --gff or disable annotation with --skip_annotation.")
        }
        error("--gff must be a readable local file: ${path}")
    }
    if (!(gff.name ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("--gff basename must start with a letter, digit or underscore and contain only letters, digits, dots, underscores and hyphens: ${gff.name}")
    }
    return tuple([id: gff.baseName], gff)
}

def gffSeqid(line) {
    if (line.startsWith('#')) {
        def region = line =~ /^##sequence-region[ \t]+(\S+)[ \t]+([0-9]+)[ \t]+([0-9]+)[ \t]*$/
        if (region.matches()) {
            def start = region.group(2).toBigInteger()
            def end = region.group(3).toBigInteger()
            return start > 0 && end >= start ? region.group(1) : null
        }
        return null
    }
    def columns = line.split('\t', -1)
    return columns.size() == 9 ? columns[0] : null
}

def validateGffContigs(gff, fai) {
    def missing = fai.readLines().collect { line -> line.split('\t', 2)[0] }.toSet()
    if (!missing) {
        error("Cannot validate GFF ${gff.name}: query FASTA index ${fai.name} is empty.")
    }
    gff.withReader { reader ->
        reader
            .lines()
            .takeWhile { line -> line.trim() != '##FASTA' }
            .anyMatch { line -> missing.remove(gffSeqid(line)) && missing.isEmpty() }
    }
    if (!missing.isEmpty()) {
        error("GFF ${gff.name} is missing contigs from the query FASTA index ${fai.name}: ${missing.sort().join(', ')}. Supply a matching GFF/GFF3 with --gff or disable annotation with --skip_annotation.")
    }
}

def localMinimap2Index(value) {
    if (!(value instanceof CharSequence) || value.contains('://') || !(value ==~ /.+\.mmi$/)) {
        error("--minimap2_index must be a single local Minimap2 index file (.mmi).")
    }
    def index = file(value, glob: false)
    if (!index.isFile() || !java.nio.file.Files.isReadable(index)) {
        error("--minimap2_index must be a readable local file: ${value}")
    }
    if (!(index.name ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error("--minimap2_index basename must start with a letter, digit or underscore and contain only letters, digits, dots, underscores and hyphens: ${index.name}")
    }
    return index
}

def referenceUriToTuple(url) {
    def path = file(file(new URI(url.toString()).path).name)
    tuple([id: path.baseName], url, path.extension)
}

workflow PREPARE_REFERENCES {
    take:
    queryurl
    hosturl
    query_fasta
    host_fasta
    minimap2_index
    gff
    skip_annotation
    ch_ont_present // emits true once for ONT input, otherwise empty

    main:
    // Explicit local files take precedence independently; validate before launching tasks.
    def local_query = query_fasta != null ? localReference(query_fasta, 'query_fasta') : null
    def local_host = host_fasta != null ? localReference(host_fasta, 'host_fasta') : null
    def local_mmi = minimap2_index != null ? localMinimap2Index(minimap2_index) : null
    def annotation_gff = skip_annotation ? null : localGff(gff, "${projectDir}/assets/PlasmoDB-71_Pfalciparum3D7.gff")
    // Detect existing auxiliary files alongside the supplied reference FASTA.
    def auxiliaryFiles = [:]
    if (local_query != null) {
        def reference = local_query[1]
        def referenceFilename = reference.name.replaceFirst(/\.gz$/, '')
        def referenceName = referenceFilename.replaceFirst(/\.(fa|fasta|fna)$/, '')
        auxiliaryFiles.fai = file(reference.resolveSibling("${referenceFilename}.fai"), checkIfExists: false, glob: false)
        auxiliaryFiles.dict = file(reference.resolveSibling("${referenceName}.dict"), checkIfExists: false, glob: false)
        def bwa = ['0123', 'amb', 'ann', 'bwt.2bit.64', 'pac'].collect {
            file(reference.resolveSibling("${referenceFilename}.${it}"), checkIfExists: false, glob: false)
        }
        // A present but invalid auxiliary file (including a broken symlink) is an input error.
        (auxiliaryFiles.values() + bwa).each { asset ->
            if (java.nio.file.Files.exists(asset, java.nio.file.LinkOption.NOFOLLOW_LINKS) && (!asset.isFile() || !java.nio.file.Files.isReadable(asset))) {
                error("Reference auxiliary file must be a regular readable file: ${asset}")
            }
        }
        // Treat BWA indexes as a complete set: never mix supplied and rebuilt auxiliary files.
        auxiliaryFiles.bwa = bwa.every { it.exists() } ? bwa : null
    }
    def query = local_query != null ? local_query : referenceUriToTuple(queryurl)
    def host = local_host != null ? local_host : (hosturl ? referenceUriToTuple(hosturl) : null)
    // TODO: Avoid query/host publication filename collisions.

    // A reference is shared by every sample and interval: keep reusable value channels.
    ch_query = local_query != null ? channel.value(query) : DOWNLOAD_QUERYFASTA(channel.value(query)).outfile
    if (host != null) {
        ch_host = local_host != null ? channel.value(host) : DOWNLOAD_HOSTFASTA(channel.value(host)).outfile
        def host_gzip = local_host != null ? host[1].extension == 'gz' : host[2] == 'gz'
        hostfasta = (host_gzip ? GUNZIP_HOSTFASTA(ch_host).gunzip : ch_host).map { meta, fasta -> fasta }
    }
    else {
        hostfasta = channel.value([])
    }
    def query_gzip = local_query != null ? query[1].extension == 'gz' : query[2] == 'gz'
    queryfasta = (query_gzip ? GUNZIP_QUERYFASTA(ch_query).gunzip : ch_query).map { meta, fasta -> tuple([id: fasta.baseName], fasta) }
    queryfai = auxiliaryFiles.fai?.exists()
        ? queryfasta.map { meta, fasta -> tuple(meta, auxiliaryFiles.fai) }
        : SAMTOOLS_FAIDX(queryfasta.map { meta, fasta -> tuple(meta, fasta, []) }, false).fai
    ch_gff = annotation_gff == null
        ? channel.empty()
        : queryfai.map { _meta, fai ->
            validateGffContigs(annotation_gff[1], fai)
            return annotation_gff
        }
    querydict = auxiliaryFiles.dict?.exists()
        ? queryfasta.map { meta, fasta -> tuple(meta, auxiliaryFiles.dict) }
        : GATK4_CREATESEQUENCEDICTIONARY(queryfasta).dict
    // ONT-only work is gated by raw sample presence, independently of Filtlong.
    if (local_mmi != null) {
        ch_ont_index = queryfasta
            .combine(ch_ont_present)
            .map { meta, _fasta, _present ->
                if (host != null) {
                    log.warn("Using --minimap2_index (${local_mmi.name}) with a host reference: assuming the index covers both query and host references; duplicate contig ID check (FALINT) was skipped.")
                }
                tuple([id: host != null ? 'parasite_host' : meta.id], local_mmi)
            }
    }
    else {
        def ont_query = queryfasta.combine(ch_ont_present).map { meta, fasta, _present -> tuple(meta, fasta) }
        if (host != null) {
            FIND_CONCATENATE(
                ont_query.combine(hostfasta).map { _meta, parasite, host_reference -> tuple([id: 'parasite_host'], [parasite, host_reference]) }
            )
            FALINT(FIND_CONCATENATE.out.file_out)
            FALINT.out.error_log.subscribe { meta, log ->
                error("Invalid ${meta.id} FASTA (FALINT):\n${log.text.trim()}")
            }
            ont_reference = FIND_CONCATENATE.out.file_out
                .join(FALINT.out.success_log, failOnMismatch: false)
                .map { meta, fasta, _success_log -> tuple(meta, fasta) }
        }
        else {
            ont_reference = ont_query
        }
        ch_ont_index = MINIMAP2_INDEX(ont_reference).index
    }

    // BWAMEM3_MEM accepts path collections as well as generated index directories.
    // Stage only the exact five auxiliary files, never their parent with unrelated indexes.
    querybwamem3 = auxiliaryFiles.bwa != null
        ? queryfasta.map { meta, fasta -> tuple(meta, auxiliaryFiles.bwa) }
        : BWAMEM3_INDEX(queryfasta).index

    emit:
    queryfasta
    queryfai
    querydict
    querybwamem3
    hostfasta
    gff = ch_gff
    ont_index = ch_ont_index.first()
}
