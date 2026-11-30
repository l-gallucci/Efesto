# Imports through InterPro

[InterPro](https://www.ebi.ac.uk/interpro/) · [Paysan-Lafosse et al. (2023)](https://doi.org/10.1093/nar/gkac993)

InterPro is an access point for member-database signatures, rather than an
independent HMM construction method. The original Pfam or NCBIfam accession
identifies the provider; refer to that provider's model record for construction.

{{source_summary_interpro}}

## Treatment in Efesto

| Imports | Treatment |
|---|---|
| NF037942 | Retained under siderophore synthesis. |
| PF16525.11 | Official Pfam profile under `Heme-Transport`, replacing FeGenie's PF16525.5. Source matrix and full-sequence GA 27.4 are retained. |
| MamH/MamJ-related NF040986 / NF040987 | Retained under `Magnetosome-Formation`. |
| NF040985 | Magnetosome-related entry retained in the registry but excluded from searches under the existing low-seed criterion. |
| NF040982 / NF040984 | Competence/virulence entries excluded from ordinary metal annotation. |
| NF041018 / NF041019 / NF041020 | Glyceraldehyde-dehydrogenase entries removed from the distributed metal library. |

Enabled member-database imports retain source HMM parameters and full-sequence
GA cutoffs. These are provider thresholds, not Efesto-estimated values.
