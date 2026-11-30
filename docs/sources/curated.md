# Profiles built for Efesto

Efesto-built profiles use accession-linked NCBI/UniProt sequence sets, combining
literature-linked references with related homologs. FASTA files, alignments,
references and commands are provided in
[data/seeds/curated](https://github.com/l-gallucci/Efesto/tree/main/data/seeds/curated).

{{source_summary_curated}}

Sequences are aligned with MAFFT `--auto` and converted into HMMs with HMMER
`hmmbuild` (documented versions: MAFFT 7.526 and HMMER 3.4). Operating cutoffs are
selected separately and recorded in the registry; they are not source GA values
or automatic outputs of `hmmbuild`. NSEQ counts training records, not independent
functional experiments.

{{curated_table}}

| Profile | Scope |
|---|---|
| [CymA](https://doi.org/10.1128/jb.179.4.1143-1152.1997) | Experimental replacement of the FeGenie profile. Multifunctional respiratory component, including Fe(III) respiration; not an Fe-specific terminal reductase. |
| [CbcL](https://doi.org/10.1016/j.bioelechem.2015.08.003) | Inner-membrane electron transfer associated with low-potential Fe(III) respiration in the reference organism. A homolog hit alone does not establish iron reduction. |
| [DA_402](https://doi.org/10.1038/s41586-025-09467-0) | Candidate electron-transfer family with provisional functional scope. |
| [ImoA](https://doi.org/10.1128/mbio.02150-22) | Excluded: its characterized quinol-oxidation role does not establish native Fe(II) oxidation. |

MtrA and MtoA use the original [FeGenie profiles](fegenie.md), not Efesto rebuilds.
