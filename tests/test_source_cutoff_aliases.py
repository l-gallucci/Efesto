# SPDX-License-Identifier: AGPL-3.0-only
"""Source export filenames must not silently replace published cutoffs by zero."""
import csv
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def importer():
    spec = importlib.util.spec_from_file_location('cutoff_alias_importer', ROOT/'scripts/curate_hmm_library.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_source_export_suffixes_preserve_accession_versions():
    m = importer()
    models = [{'stem':'MbtG_NP_216894.1.txt-nr'}, {'stem':'HmoB'}, {'stem':'EntD'},
              {'stem':'MbtG_NP_216894.2'}]
    result, stats = m.apply_cutoffs(models, {'MbtG_NP_216894.1':77.0, 'HmoB.hmm.tblout':171.9,'EntD.tblout':171.2})
    assert [r['cutoff'] for r in result] == [77.0,171.9,171.2,0.0]
    assert stats['fegenie_txt'] == 3 and stats['missing'] == 1


def test_ambiguous_export_aliases_do_not_choose_an_arbitrary_threshold():
    m = importer()
    with pytest.raises(ValueError, match='Conflicting source cutoff aliases'):
        m.apply_cutoffs([{'stem':'profile'}], {'profile.hmm.tblout':20, 'profile.txt-nr':40})


def test_user_override_has_priority_over_ambiguous_source_aliases():
    m = importer()
    result, stats = m.apply_cutoffs([{'stem':'profile'}],
        {'profile.hmm.tblout':20,'profile.txt-nr':40}, {'profile':60})
    assert result[0]['cutoff'] == 60 and stats['extra'] == 1


def test_published_source_cutoffs_are_preserved_in_the_runtime_library():
    # Independent values from FeGenie HMM-bitcutoffs.txt at source revision
    # 8efc74cabfd09680050e35b4deafc5db33e381fb, not newly fitted thresholds.
    expected = {
        'HemO_Heme_oxygenase_Neisseria_Meningitidis_PDB_1p3t':17.2,
        'HmoB_Heme_oxygenase_Bacillus_subtilis_subsp_spizizenii_str_W23_pdb_4fvc':171.9,
        'HupZ_Heme_binding_Group_A_Streptococcus_pdb_5esc':17.1,
        'Sid_AcsB_Achromobactin_siderophore_synthesis_Dickeya_chrysanthemi_AAL14564.1.txt-nr':33.8,
        'Sid_AcsF_Achromobactin_siderophore_synthesis_Pseudomonas_syringae_EPF66771.1.txt-nr':20.0,
        'Sid_EntD_enterobactin_synthesis_Ecoli':171.2,
        'Sid_MbtC_Mycobactin_biosynthesis_Mycobacterium_tuberculosis_NP_216898.1.txt-nr':19.2,
        'Sid_MbtD_Mycobactin_biosynthesis_Mycobacterium_tuberculosis_NP_216897.1.txt-nr':34.8,
        'Sid_MbtG_Mycobactin_biosynthesis_Mycobacterium_tuberculosis_NP_216894.1.txt-nr':77.0,
        'Sid_MbtH_Mycobactin_biosynthesis_Mycobacterium_tuberculosis_NP_216893.1.txt-nr':35.1,
        'Sid_MbtI_Mycobactin_biosynthesis_Mycobacterium_tuberculosis_NC_000962.3.txt-nr':66.0,
        'Sid_MbtJ_Mycobactin_biosynthesis_Mycobacterium_tuberculosis_YP_177876.1.txt-nr':256.9,
        'Sid_RhbE_Rhizobactin_siderophore_biosynthesis_Rhizobium_meliloti_Q9Z3Q8.txt-nr':324.8,
        'Sid_VibD_Vibriobactin_siderophore_biosynthesis_Vibrio_cholerae_AAD48884.1.txt-nr':20.0,
        'Sid_ViuB_Vibriobactin_siderophore_transport_utilization_protein_Vibrio_cholerae_A5F660.txt-nr':27.3,
    }
    registry = {r['stem']:r for r in csv.DictReader((ROOT/'hmm_library/hmm_registry.tsv').open(), delimiter='\t')}
    cutoffs = dict(line.split() for line in (ROOT/'hmm_library/HMM-bitcutoffs.txt').read_text().splitlines() if line.strip())
    for stem,value in expected.items():
        assert float(registry[stem]['cutoff']) == value
        assert float(cutoffs[stem]) == value
    assert registry['IsdI-heme-oxygenase-rep']['status'] == 'active'
    assert registry['Sid_MbtC_Mycobactin_biosynthesis_Mycobacterium_tuberculosis_NP_216898.1.txt-nr']['status'].startswith('deprecated')
