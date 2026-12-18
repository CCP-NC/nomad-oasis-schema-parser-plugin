import os

# Import first to register the plugin normalizer entry points, avoiding
# a circular import when CCPNCNormalizer is imported directly below.
import nomad.normalizing  # noqa: F401
import pytest
import structlog
from nomad.datamodel import EntryArchive

from nomad_oasis_schema_parser_plugin.normalizers.normalizer import CCPNCNormalizer
from nomad_oasis_schema_parser_plugin.parsers.parser import CCPNCMagresParser

DATA_DIR = os.path.join(os.path.dirname(__file__), '..', 'data')


def get_logger():
    return structlog.get_logger('test')


def test_parser_read_magres_json():
    """Test parser can read magres and json and populate metadata correctly."""
    parser = CCPNCMagresParser()
    archive = EntryArchive()
    logger = get_logger()

    # Test parsing when accompanying json file is found
    magres_path = os.path.join(DATA_DIR, 'qe_generated.magres')
    parser.parse(magres_path, archive, logger)
    # Check some key metadata fields
    assert archive.data.ccpnc_metadata.material_properties.chemical_name == 'Kaolinite'
    assert (
        archive.data.ccpnc_metadata.publication_record.doi
        == '10.1016/j.clay.2018.12.013'
    )
    # Raw source data has 'pddl'; normalize_license() maps it to the
    # canonical ELN dropdown label.
    assert archive.data.ccpnc_metadata.ccpnc_record.license == 'PDDL v1.0'
    assert (
        archive.data.ccpnc_metadata.external_database_reference.external_database_reference_code
        == '1896953'
    )

    # Check number of atoms, elements, or other quantities
    sim = archive.data
    mat = sim.ccpnc_metadata.material_properties
    TOLERANCE = 1e-6
    # For Kaolinite, check elements and ratios
    assert set(mat.formula[i]['species'] for i in range(len(mat.formula))) == {
        'Al',
        'H',
        'O',
        'Si',
    }
    assert abs(sum(mat.elements_ratios) - 1.0) < TOLERANCE


def test_parser_read_magres_csv():
    """Test parser can read magres and csv and populate metadata correctly."""
    parser = CCPNCMagresParser()
    archive = EntryArchive()
    logger = get_logger()

    # Test parsing when accompanying csv file is found (json not found)
    magres_path = os.path.join(DATA_DIR, 'multi_upload_file1.magres')
    parser.parse(magres_path, archive, logger)
    # Check some key metadata fields
    assert archive.data.ccpnc_metadata.material_properties.chemical_name.startswith(
        '5-Hydroxy'
    )
    assert (
        archive.data.ccpnc_metadata.publication_record.doi == '10.1002/anie.201908914'
    )
    # Raw source data has 'pddl'; normalize_license() maps it to the
    # canonical ELN dropdown label.
    assert archive.data.ccpnc_metadata.ccpnc_record.license == 'PDDL v1.0'
    assert (
        archive.data.ccpnc_metadata.external_database_reference.external_database_reference_code
        == 'BINMEQ05'
    )


def test_parser_handles_qe_generated_magres_with_missing_metadata():
    """
    Test that the parser correctly extracts program name and version from
    a QE-GIPAW magres file with minimal/incomplete calculation metadata.
    """
    DATA_DIR = os.path.join(os.path.dirname(__file__), '..', 'data')
    magres_path = os.path.join(DATA_DIR, 'qe_generated.magres')

    parser = CCPNCMagresParser()
    archive = EntryArchive()
    logger = get_logger()

    parser.parse(magres_path, archive, logger)

    # The parser should set the program name and version correctly
    program = archive.data.program
    assert program.name == 'Quantum ESPRESSO'
    # For this test file, version should be extracted from calc_code ("QE-GIPAW 5.x")
    assert program.version == '5.x'


def test_normalizer_populates_nested_nmr_sites():
    """
    CCPNCNormalizer populates `results.properties.spectroscopic.nmr_sites` with
    one correlated per-site NMRSite combining magnetic shielding and EFG
    invariants, keyed by `site_label`, and preserves any pre-populated
    `atom_types` tags.
    """
    parser = CCPNCMagresParser()
    archive = EntryArchive()
    logger = get_logger()

    magres_path = os.path.join(DATA_DIR, 'multi_upload_file1.magres')
    parser.parse(magres_path, archive, logger)

    normalizer = CCPNCNormalizer()
    normalizer._populate_nmr_sites(archive, logger)

    nmr_sites = archive.results.properties.spectroscopic.nmr_sites
    assert len(nmr_sites) > 0

    first_three_labels = [site.site_label for site in nmr_sites[:3]]
    assert first_three_labels == ['H_1', 'H_2', 'H_3']

    first_site = nmr_sites[0]
    assert first_site.element == 'H'
    assert first_site.atom_index is not None
    assert first_site.multiplicity >= 1
    assert len(first_site.equivalent_atom_indices) == first_site.multiplicity
    assert first_site.atom_index == first_site.equivalent_atom_indices[0]
    assert first_site.magnetic_shielding_isotropy is not None
    assert first_site.magnetic_shielding_anisotropy is not None
    assert first_site.magnetic_shielding_asymmetry is not None
    assert first_site.magnetic_shielding_span is not None
    assert first_site.magnetic_shielding_skew is not None
    assert first_site.efg_vzz is not None
    assert first_site.efg_asymmetry is not None
    assert first_site.efg_cq is not None
    assert first_site.efg_cq_isotope == '2H'

    # Total multiplicity across unique sites must equal total atoms with NMR data
    n_atoms = len(archive.data.model_system[0].particle_states)
    assert sum(int(s.multiplicity) for s in nmr_sites) == n_atoms

    # Verify Cq = 0.23496477815245767 * Q(2H=2.86 mb) * Vzz(a.u.)
    vzz_au = first_site.efg_vzz.to('a_u_efg').magnitude
    cq_mhz = first_site.efg_cq.to('MHz').magnitude
    assert cq_mhz == pytest.approx(0.23496477815245767 * 2.86 * vzz_au, abs=1e-5)

    # Pre-populated chemical_group and atom_types on a multiplicity > 1 site must
    # survive re-normalization without splitting symmetry-equivalent sites, and
    # roll up into entry-level chemical_groups.
    orig_site_count = len(nmr_sites)
    orig_mult = int(first_site.multiplicity)
    assert orig_mult > 1
    first_site.chemical_group = 'benzene'
    first_site.atom_types = ['aromatic_H', 'aromatic']
    normalizer._populate_nmr_sites(archive, logger)

    spec = archive.results.properties.spectroscopic
    assert len(spec.nmr_sites) == orig_site_count
    assert int(spec.nmr_sites[0].multiplicity) == orig_mult
    assert spec.nmr_sites[0].chemical_group == 'benzene'
    assert sorted(spec.nmr_sites[0].atom_types) == ['aromatic', 'aromatic_H']
    assert list(spec.chemical_groups) == ['benzene']

    # Clearing chemical_group and re-normalizing must clear stale chemical_groups
    spec.nmr_sites[0].chemical_group = None
    normalizer._populate_nmr_sites(archive, logger)
    assert not spec.chemical_groups


def test_auto_computed_material_properties_without_json():
    """
    When no JSON/CSV metadata is supplied, CCPNCMagresParser still populates
    computable material properties (formula, stoichiometry, elements_ratios)
    directly from the parsed atomic structure.
    """
    parser = CCPNCMagresParser()
    archive = EntryArchive()
    logger = get_logger()

    magres_path = os.path.join(DATA_DIR, 'multi_upload_file1.magres')
    parser.parse(magres_path, archive, logger)

    mp = archive.data.ccpnc_metadata.material_properties
    assert mp is not None
    assert len(mp.formula) > 0
    assert len(mp.stoichiometry) == len(mp.formula)
    assert sum(mp.elements_ratios) == pytest.approx(1.0, abs=1e-6)


def test_eln_resolution_per_entry_and_shared_subdirectory(tmp_path):
    """
    Verify:
    - Shared upload-level `metadata.archive.json` matches subdirectory `.magres`
      entries via upload-relative `main_entries` and preserves
      `external_database_name_other`.
    - Per-entry `<stem>_metadata.archive.json` takes precedence over shared ELN.
    - `CCPNCMetadataELN.normalize()` triggers reprocessing for all `main_entries`.
    """
    import json
    import shutil
    from types import SimpleNamespace

    from nomad_oasis_schema_parser_plugin.schema_packages.eln_metadata import (
        CCPNCMetadataELN,
    )

    subdir = tmp_path / 'study_a'
    subdir.mkdir()
    src_magres = os.path.join(DATA_DIR, 'multi_upload_file1.magres')
    magres_a = subdir / 'compound_a.magres'
    magres_b = subdir / 'compound_b.magres'
    shutil.copy(src_magres, magres_a)
    shutil.copy(src_magres, magres_b)

    # 1. Shared upload-level ELN at upload root
    shared_eln = {
        'data': {
            'main_entry': 'study_a/compound_a.magres',
            'main_entries': ['study_a/compound_a.magres', 'study_a/compound_b.magres'],
            'chemical_name': 'Shared Crystal',
            'license': 'PDDL v1.0',
            'external_database_name': 'other',
            'external_database_name_other': 'custom_db',
            'external_database_reference_code': 'REF-123',
        }
    }
    (tmp_path / 'metadata.archive.json').write_text(json.dumps(shared_eln))

    # 2. Per-entry override for compound_b only
    per_entry_eln = {
        'data': {
            'main_entry': 'study_a/compound_b.magres',
            'chemical_name': 'Specific Compound B',
            'license': 'ODC BY v1.0',
        }
    }
    (subdir / 'compound_b_metadata.archive.json').write_text(json.dumps(per_entry_eln))

    logger = get_logger()

    # Parse compound_a -> gets shared upload-level ELN + external_database_name_other
    archive_a = EntryArchive()
    archive_a.metadata = SimpleNamespace(mainfile='study_a/compound_a.magres')
    CCPNCMagresParser().parse(str(magres_a), archive_a, logger)
    meta_a = archive_a.data.ccpnc_metadata
    assert meta_a.material_properties.chemical_name == 'Shared Crystal'
    assert meta_a.ccpnc_record.license == 'PDDL v1.0'
    ext_ref = meta_a.external_database_reference
    assert ext_ref.external_database_name == 'other'
    assert ext_ref.external_database_name_other == 'custom_db'
    assert ext_ref.external_database_reference_code == 'REF-123'

    # Parse compound_b -> per-entry ELN takes precedence
    archive_b = EntryArchive()
    archive_b.metadata = SimpleNamespace(mainfile='study_a/compound_b.magres')
    CCPNCMagresParser().parse(str(magres_b), archive_b, logger)
    meta_b = archive_b.data.ccpnc_metadata
    assert meta_b.material_properties.chemical_name == 'Specific Compound B'
    assert meta_b.ccpnc_record.license == 'ODC BY v1.0'

    # Verify CCPNCMetadataELN.normalize() triggers reprocessing for all main_entries
    reprocessed = []
    fake_ctx = SimpleNamespace(
        process_updated_raw_file=lambda path, allow_modify=True: reprocessed.append(
            (path, allow_modify)
        )
    )
    eln = CCPNCMetadataELN(
        main_entry='study_a/compound_a.magres',
        main_entries=['study_a/compound_a.magres', 'study_a/compound_b.magres'],
        trigger_update_main_metadata=True,
    )
    fake_archive = SimpleNamespace(m_context=fake_ctx)
    eln.normalize(fake_archive, logger)
    assert reprocessed == [
        ('study_a/compound_a.magres', True),
        ('study_a/compound_b.magres', True),
    ]
    assert eln.trigger_update_main_metadata is False


def test_normalizer_skips_non_ccpnc_archive_with_none_logger():
    """CCPNCNormalizer must safely no-op on non-CCPNC archives even when logger=None."""
    archive = EntryArchive()
    CCPNCNormalizer().normalize(archive, logger=None)
    assert archive.results is None


def test_group_equivalent_sites_checks_full_eigenvalues_and_warns():
    """_group_equivalent_sites compares all 3 symmetric MS/EFG eigenvalues:
    - Rotated tensors with matching eigenvalues stay grouped with no warning.
    - Same sigma_iso and span but differing middle eigenvalue (skew) sub-split & warn.
    - Small within-tolerance eigenvalue spread stays grouped & logs a warning.
    """
    from types import SimpleNamespace

    import numpy as np
    from nomad.units import ureg

    from nomad_oasis_schema_parser_plugin.schema_packages.schema_package import NMRSite

    warnings: list[str] = []
    fake_logger = SimpleNamespace(warning=lambda msg: warnings.append(str(msg)))

    def make_site(label: str, iso: float, span: float, vzz: float = 0.2):
        s = NMRSite()
        s.element = 'C'
        s.site_label = label
        s.magnetic_shielding_isotropy = iso * ureg('ppm')
        s.magnetic_shielding_span = span * ureg('ppm')
        s.efg_vzz = vzz * ureg('a_u_efg')
        s.efg_asymmetry = 0.2
        return s

    # 1. Exact rotated tensors -> stay grouped, zero warnings
    theta = np.deg2rad(37.0)
    rot = np.array(
        [
            [np.cos(theta), -np.sin(theta), 0.0],
            [np.sin(theta), np.cos(theta), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    ms_diag = np.diag([10.0, 50.0, 90.0])
    ms_rot = rot @ ms_diag @ rot.T
    # Add antisymmetric part to verify symmetrization strips it cleanly
    asym_noise = np.array([[0.0, 5.0, -3.0], [-5.0, 0.0, 2.0], [3.0, -2.0, 0.0]])
    ms_rot_asym = ms_rot + asym_noise
    efg_diag = np.diag([-0.08, -0.12, 0.20])
    efg_rot = rot @ efg_diag @ rot.T

    e1 = (
        CCPNCNormalizer._symmetric_eigenvalues(
            SimpleNamespace(value=ms_diag * ureg('ppm')), 'ppm'
        ),
        CCPNCNormalizer._symmetric_eigenvalues(
            SimpleNamespace(value=efg_diag * ureg('a_u_efg')), 'a_u_efg'
        ),
    )
    e2 = (
        CCPNCNormalizer._symmetric_eigenvalues(
            SimpleNamespace(value=ms_rot_asym * ureg('ppm')), 'ppm'
        ),
        CCPNCNormalizer._symmetric_eigenvalues(
            SimpleNamespace(value=efg_rot * ureg('a_u_efg')), 'a_u_efg'
        ),
    )
    grouped = CCPNCNormalizer._group_equivalent_sites(
        [
            (0, 0, make_site('C_1', 50.0, 80.0), e1),
            (1, 0, make_site('C_2', 50.0, 80.0), e2),
        ],
        logger=fake_logger,
    )
    expected_pair = 2
    assert len(grouped) == 1
    assert grouped[0].multiplicity == expected_pair
    assert list(grouped[0].equivalent_atom_indices) == [0, 1]
    assert warnings == []

    # 2. Same sigma_iso and span but differing middle eigenvalue (skew) -> split & warn
    eig_skew_a = ((0.0, 60.0, 90.0), None)
    eig_skew_b = ((0.0, 40.0, 90.0), None)
    s_a = make_site('C_1', 50.0, 90.0)
    s_b = make_site('C_2', 50.0, 90.0)
    split = CCPNCNormalizer._group_equivalent_sites(
        [(0, 0, s_a, eig_skew_a), (1, 0, s_b, eig_skew_b)],
        logger=fake_logger,
    )
    assert len(split) == expected_pair
    assert any('sub-split' in w for w in warnings)

    # 3. Within-tolerance MS eigenvalue spread (0.03 ppm) -> stays grouped & warns
    warnings.clear()
    eig_drift_a = ((10.00, 50.00, 90.00), (-0.08, -0.12, 0.20))
    eig_drift_b = ((10.03, 50.00, 90.00), (-0.08, -0.12, 0.20))
    drifted = CCPNCNormalizer._group_equivalent_sites(
        [
            (0, 0, make_site('C_1', 50.0, 80.0), eig_drift_a),
            (1, 0, make_site('C_2', 50.01, 79.97), eig_drift_b),
        ],
        logger=fake_logger,
    )
    assert len(drifted) == 1
    assert drifted[0].multiplicity == expected_pair
    assert any('eigenvalue spread' in w for w in warnings)
