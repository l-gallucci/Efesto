# References and citations

Cite the sources applicable to the library and optional tools used in your run.
The runtime provenance table and registry identify the relevant model sources.


If you use Efesto, cite all of the following that apply:

## Model sources

Construction references and Efesto-specific changes are listed on each source page:

- [FeGenie](sources/fegenie.md)
- [MetHMMDB](sources/methmmdb.md)
- [Tabuteau et al. and KOfam-derived profiles](sources/tabuteau.md)
- [MnOxGeneTool](sources/mnoxgenetool.md)
- [NCBI protein family models and TIGRFAMs](sources/ncbifam.md)
- [Pfam](sources/pfam.md)
- [InterPro imports](sources/interpro.md)
- [Efesto-built profiles and functional references](sources/curated.md)

## Optional tools

**UniOP** (operon prediction, if using `--operon_prediction`):
> Su H, Zhang R, Söding J (2024) *UniOP: a universal operon prediction for high-throughput prokaryotic (meta-)genomic data using intergenic distance.* bioRxiv. [doi:10.1101/2024.11.11.623000](https://doi.org/10.1101/2024.11.11.623000)

**eggNOG-mapper** (annotation comparison and rescue of flagged candidates rejected by the first-pass filters, if using `--eggnog_annotations` or `--run_eggnog`):
> Cantalapiedra CP et al. (2021) *eggNOG-mapper v2: Functional Annotation, Orthology Assignments, and Domain Prediction at the Metagenomic Scale.* Mol. Biol. Evol. 38(12):5825–5829. [doi:10.1093/molbev/msab293](https://doi.org/10.1093/molbev/msab293)

**Phobius** (topology/motif consistency check, if using `--topology_check`):
> Käll L, Krogh A, Sonnhammer ELL (2004) *A Combined Transmembrane Topology and Signal Peptide Prediction Method.* J. Mol. Biol. 338(5):1027–1036. [doi:10.1016/j.jmb.2004.03.016](https://doi.org/10.1016/j.jmb.2004.03.016)

**Foldseek + ProstT5** (optional structural comparisons, if using `--run_struct_confirmation`):
> van Kempen M et al. (2023) *Fast and accurate protein structure search with Foldseek.* Nat. Biotechnol. [doi:10.1038/s41587-023-01773-0](https://doi.org/10.1038/s41587-023-01773-0)
> Heinzinger M et al. (2024) *Bilingual language model for protein sequence and structure.* NAR Genomics and Bioinformatics. [doi:10.1093/nargab/lqae150](https://doi.org/10.1093/nargab/lqae150)

## Conditions of use

Citation does not replace permission or source-specific conditions. Consult
[Third-party sources and conditions of use](../THIRD_PARTY_NOTICES.md) and the
[per-model source notices](../hmm_library/model_licenses.tsv). These identify
original licenses, use restrictions and unresolved redistribution terms.
