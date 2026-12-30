# nf-core/pathogenepidemiology: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of nf-core/pathogenepidemiology, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Reuse pre-built Minimap2 `.mmi` indexes for ONT alignment via `--minimap2_index`. ([#104](https://github.com/nf-core/pathogenepidemiology/pull/104), [@tranphuongminh2346](https://github.com/tranphuongminh2346))
- Add FastQC and NanoPlot reports for raw and filtered reads. ([#103](https://github.com/nf-core/pathogenepidemiology/pull/103), [@vmduarut](https://github.com/vmduarut))
- Add ONT read preprocessing and competitive parasite-host alignment. Mapped primary parasite alignments that overlap the selected core BED are retained, and short-read preprocessing is unchanged.
- Call ONT WGS variants with DeepVariant and merge ONT and short-read calls for annotation and per-sample phylogeny consensus. Share calling intervals between WGS tracks. ([@vmduarut](https://github.com/vmduarut))
- Resolve samplesheet IDs from `sample`, `sample_accession` or `run_accession`. Reject duplicate IDs and unsupported platform or library strategy values before analysis routing. ([#88](https://github.com/nf-core/pathogenepidemiology/pull/88), [@vmduarut](https://github.com/vmduarut))
- Add cohort BCF annotation with `bcftools csq` by default or optional fastVEP via `--annotator`, using a configurable GFF resource and writing `<outdir>/annotation/cohort.annotated.bcf.gz` and its index. ([@vmduarut](https://github.com/vmduarut))

### `Fixed`

- Guard `PATHOGENEPIDEMIOLOGY` against missing or unsupported `library_strategy` values before analysis routing (complementing samplesheet schema validation at initialisation) and route `AMPLICON` BAMs explicitly instead of matching every non-`WGS` sample. ([#58](https://github.com/nf-core/pathogenepidemiology/issues/58), [@tranphuongminh2346](https://github.com/tranphuongminh2346))
- Publish the final ONT cohort BCF and index in `varcalls/`. Use `cohort.<library_strategy>.<platform>.<caller>` names for cohort outputs across sequencing platforms. ([#101](https://github.com/nf-core/pathogenepidemiology/pull/101), [@vmduarut](https://github.com/vmduarut))

### `Dependencies`

### `Deprecated`
